// Viscoplastic sheet rheology, nested multi-resolution Picard solve and face-flux
// projection share one mechanical step (611 lines).
#include "sphere/fn/SphereRheology.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/LidMomentum.hpp"
#include "sphere/fn/LidMultigrid.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereSubduction.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <limits>

namespace derivean::sim {
namespace {

LidColumnStress columnStressAt(const SpherePlanet& planet, int cell, double years) {
    const double potential = sphereColumnLoadAt(planet, size_t(cell)).potential * JulianYear / BasalDrag;
    // Under in-plane compression the lid and crust thicknesses grow
    // together. G is quadratic in thickness. The positive derivative
    // enters the implicit term as a restoring pressure.
    const double mobile = 1.0 - planet.magmaShare[cell];
    return {potential, years * mobile * std::max(0.0, 2.0 * potential)};
}

Vec3 parallelTransport(Vec3 v, Vec3 from, Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

struct RheologyWorkspace {
    std::vector<double> surfaceKelvin;
    std::vector<LidStrain> rates;
    std::vector<Vec3> basalTarget;
    std::vector<LidColumnStress> columnStress;
    std::vector<Vec3> slabPull;
    std::vector<double> basalDragScale;
    std::vector<double> passiveDragScale;
    std::vector<double> cachedLid;
    std::vector<double> cellCraton;
    std::vector<double> cellDamage;
    std::vector<LidStrengthProfile> strengthProfiles;
    std::vector<uint32_t> pathStart;
    std::vector<double> lengthSquared, updated;
    std::vector<Vec3> bestVelocity;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
    // Nested coarse-level (L-1) scratch for multi-resolution L6+ plate mechanics.
    std::vector<double> cLid, cSurfaceK, cBasalDragScale, cPassiveDragScale;
    std::vector<Vec3> cBasalTarget, cSlabPull, cVelocity, cBestVelocity;
    std::vector<LidColumnStress> cColumnStress;
    std::vector<LidStrain> cRates, cBestRates;
    std::vector<LidStrengthProfile> cStrengthProfiles;
    std::vector<double> cLengthSquared, cUpdated, cBestLengths;
    std::vector<double> cPlasticFrac, cCompression, cLocalizedClosing;
    std::vector<double> plasticFrac;
};

RheologyWorkspace& rheologyWorkspace() {
    static thread_local RheologyWorkspace ws;
    return ws;
}

} // namespace

LidFlow solveSphereRheology(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const size_t nSize = size_t(n);
    auto cells = [&](auto&& fn) {
        if (workers && n >= 4096) workers->parallelFor(n, fn, 2048);
        else fn(0, n);
    };

    auto& ws = rheologyWorkspace();
    ws.surfaceKelvin.resize(nSize);
    ws.rates.assign(nSize, LidStrain{});
    ws.basalTarget.resize(nSize);
    ws.columnStress.resize(nSize);
    auto& surfaceKelvin = ws.surfaceKelvin;
    auto& rates = ws.rates;
    auto& basalTarget = ws.basalTarget;
    auto& columnStress = ws.columnStress;
    const bool hasUnderthrust = !planet.tectonics.underthrust.empty();
    const bool hasDeepPull = !planet.tectonics.slabPullMass.empty();
    const bool hasPull = hasDeepPull || hasUnderthrust;
    if (hasPull) ws.slabPull.assign(nSize, Vec3{});
    else ws.slabPull.clear();
    auto& slabPull = ws.slabPull;
    LidFlow flow;
    if (hasUnderthrust) flow.openedCells.resize(nSize);
    const double wetness = planet.ledger.waterInventory > 0.0
        ? std::clamp(planet.surfaceWater / (0.40 * planet.ledger.waterInventory), 0.0, 1.0) : 0.0;
    // Effective intact lithospheric Byerlee friction: dry stagnant-lid ~0.18 vs wet
    // intact oceanic ~0.028 (Kohlstedt et al. 1995; Moresi & Solomatov 1998; Tackley
    // 2000, Fig. 3; Coltice et al. 2019). Fault damage in LidStrength lowers mature
    // plate boundaries by 90% to ~0.0028 (Gao & Wang 2014; Bercovici & Ricard 2014).
    const double friction = std::lerp(0.18, 0.028, wetness);
    const double seconds = dtYears * JulianYear;
    double lidEnergy = 0.0;
    if (lidHeat.meanEnergy != 0.0 && lidHeat.boundaryM > 0.0) {
        // Distribute the bulk conductive energy over the original columns,
        // before the Stefan front changes them. Heat pipes already paid their
        // own local melt and crystallization budgets.
        double conductance = 0.0, area = 0.0;
        for (int i = 0; i < n; ++i) {
            conductance += grid.area[i] / std::max(lidHeat.boundaryM, lithosphereDepthAt(planet, size_t(i)));
            area += grid.area[i];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
    }
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const MantleSample mantle = sampleMantleAt(planet.mantle, grid.centre[i], (*planet.mantleCellSamples)[i]);
            const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * mantle.temp;
            surfaceKelvin[i] = localSurface;
            const double melt = primordialMeltFraction(localSurface);
            const double priorThickness = lithosphereDepthAt(planet, size_t(i));
            const double energy = lidEnergy != 0.0
                ? lidEnergy / std::max(lidHeat.boundaryM, priorThickness) : 0.0;
            stepSphereLid(planet, size_t(i), localSurface, energy, seconds);
            planet.mantleTemp[i] = float(mantle.temp);
            planet.magmaShare[i] = float(melt);
            if (melt > 0.35) planet.meltTime[i] = float(planet.time);

            const double thickness = lithosphereDepthAt(planet, size_t(i));
            basalTarget[i] = mantle.velocity;

            if (!slabPull.empty()) {
                // Crossing an open phase breaks the mechanical connection.
                // A new Stefan lid cannot pick up the descending slab.
                if (priorThickness <= 0.0 || thickness <= 0.0) {
                    if (hasDeepPull) planet.tectonics.slabPullMass[i] = {};
                    if (hasUnderthrust) flow.openedCells[i] = 1;
                }
            }
            // There is no crustal velocity in an open magma column.
            // Its mantle flow only starts driving rock once a lid forms.
            if (thickness <= 0.0) {
                planet.velocity[i] = {};
                planet.divergence[i] = planet.shearRate[i] = planet.strainRate[i] = 0.0f;
                planet.viscosity[i] = 0.0f;
                columnStress[i] = {};
            } else {
                columnStress[i] = columnStressAt(planet, i, dtYears);
                // A freshly frozen column starts its first solve at a finite
                // strain guess. A continuing sheet keeps its solved rates.
                rates[i].strain = priorThickness > 0.0 ? planet.strainRate[i] : 1.0e-15 * JulianYear;
            }
        }
    });
    const auto cellCraton = [&](int i) {
        // Mature dehydrated cratonic shields (>16 km felsic, full shield by 32 km;
        // Jordan 1978; Lenardic et al. 2003) resist interior collapse while thin juvenile
        // arcs (<16 km) stay deformable so collision thickens them into 35-65 km continents.
        return std::clamp((planet.felsic[i] / grid.area[i] - 16'000.0) / 16'000.0, 0.0, 1.0);
    };
    // Temperature-dependent asthenospheric drag (Turcotte & Schubert 2014; Korenaga 2013)
    // combined with deeper cratonic keel drag (Conrad & Lithgow-Bertelloni 2006).
    ws.basalDragScale.resize(nSize);
    ws.passiveDragScale.assign(nSize, 0.0);
    ws.cachedLid.resize(nSize);
    ws.cellCraton.resize(nSize);
    ws.cellDamage.resize(nSize);
    ws.strengthProfiles.resize(nSize);
    auto& basalDragScale = ws.basalDragScale;
    auto& passiveDragScale = ws.passiveDragScale;
    auto& cachedLid = ws.cachedLid;
    auto& cellCratonCache = ws.cellCraton;
    auto& cellDamageCache = ws.cellDamage;
    auto& strengthProfiles = ws.strengthProfiles;
    // Decouple only actively pulling trenches (> 1e10 kg/m, ~0.05% of an active slab;
    // Turcotte & Schubert 2014 §6.22) so expired exponential tails never weaken plate interiors.
    constexpr double ActivePullKgPerM = 1.0e10;
    std::vector<uint8_t> activeTrenchDonor(nSize, 0);
    if (hasUnderthrust) {
        for (const auto& p : planet.tectonics.underthrust)
            if (p.path.signedAttachedKg > ActivePullKgPerM * grid.edges[size_t(p.edge)].length)
                activeTrenchDonor[size_t(p.donor)] = 1;
    }
    if (hasDeepPull) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[size_t(i)];
            for (uint8_t k = 0; k < deg; ++k) {
                const double edgeLen = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                if (planet.tectonics.slabPullMass[size_t(i)][k] > ActivePullKgPerM * edgeLen) {
                    activeTrenchDonor[size_t(i)] = 1;
                    break;
                }
            }
        }
    }
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double craton = cellCraton(i);
            const double ambientK = planet.state.mantlePotentialKelvin + double(planet.mantleTemp[i]);
            // Convective shear boundary-layer scaling: drag D = eta / delta ~ eta^(2/3)
            // because shear-layer thickness scales as Ra^(-1/3) ~ eta^(1/3) (Turcotte &
            // Schubert 2014, §6.21). Low-viscosity oceanic asthenosphere (~5.5e19 Pa s / 200 km
            // = 0.55 * BasalDrag; Paulson & Richards 2009) vs ~2.5x stiffer deep cratonic keels
            // (~1.35e20 Pa s; Conrad & Lithgow-Bertelloni 2006).
            const double viscRatio = mantleSolidViscosityRatio(ambientK);
            const double dragTempScale = exact::cbrt(viscRatio * viscRatio);
            basalDragScale[i] = dragTempScale * std::lerp(0.55, 1.35, craton);
            if (craton > 0.0) basalTarget[i] = basalTarget[i] * std::lerp(1.0, 0.55, craton);
            const double thickness = lithosphereDepthAt(planet, size_t(i));
            cachedLid[i] = thickness;
            cellCratonCache[i] = craton;
            const double cellDamage = activeTrenchDonor[size_t(i)]
                ? std::max(0.85, double(planet.tectonics.damage[i]))
                : double(planet.tectonics.damage[i]);
            cellDamageCache[i] = cellDamage;
            if (thickness > 0.0) {
                strengthProfiles[i] = prepareLidStrengthProfile(surfaceKelvin[i], thickness, friction,
                                                                craton, cellDamage);
            }
        }
    });
    if (!slabPull.empty()) {
        // Build sparse per-donor underthrust map once (O(|underthrust|)) instead of
        // calling std::ranges::lower_bound across all N cells.
        const auto& paths = planet.tectonics.underthrust;
        const auto& mass = planet.tectonics.slabPullMass;
        ws.pathStart.assign(nSize + 1, 0);
        auto& pathStart = ws.pathStart;
        for (const auto& p : paths) ++pathStart[size_t(p.donor) + 1];
        for (int i = 0; i < n; ++i) pathStart[size_t(i + 1)] += pathStart[size_t(i)];
        cells([&](int begin, int end) {
            // Maximum oceanic subduction velocity (~12 cm/yr, Zahirovic et al. 2015) and
            // net slab pull cap (~3.5e12 N/m after bending/mantle resistance; Conrad &
            // Lithgow-Bertelloni 2002; Schellart 2004; Turcotte & Schubert 2014, §6.22).
            constexpr double TerminalSlabSpeedMPerYear = 0.12;
            constexpr double MaxNetSlabPullNPerM = 3.5e12;
            constexpr double forcePerMass = 0.14 * Gravity;
            for (int i = begin; i < end; ++i) {
                const uint32_t pBegin = pathStart[size_t(i)], pEnd = pathStart[size_t(i + 1)];
                const bool hasMass = !mass.empty();
                if ((!hasMass && pBegin == pEnd) || cachedLid[i] <= 0.0 ||
                    (!flow.openedCells.empty() && flow.openedCells[i])) continue;
                std::array<double, 6> attached{};
                bool anyAttached = false;
                if (hasMass) {
                    attached = mass[size_t(i)];
                    for (int k = 0; k < grid.degree[i]; ++k) anyAttached |= attached[k] > 0.0;
                }
                for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                    const auto& c = paths[pi];
                    const auto& edge = grid.edges[c.edge];
                    const int other = edge.left == i ? edge.right : edge.left;
                    if (cachedLid[other] <= 0.0 || (!flow.openedCells.empty() && flow.openedCells[other])) continue;
                    for (int k = 0; k < grid.degree[i]; ++k) {
                        if (grid.cellEdges[i][k] == c.edge) {
                            attached[k] += c.path.signedAttachedKg;
                            anyAttached |= attached[k] > 0.0;
                        }
                    }
                }
                if (!anyAttached) continue;
                const Vec3 up = grid.centre[i];
                Vec3 pull{};
                for (int k = 0; k < grid.degree[i]; ++k) {
                    if (attached[k] <= 0.0) continue;
                    const Vec3 across = grid.centre[grid.neighbors[i][k]];
                    const Vec3 toward = normalized(across - up * dot(up, across));
                    pull = pull + toward * (attached[k] * forcePerMass);
                }
                const double mag = length(pull);
                if (mag > 0.0) {
                    const double localPullCap = MaxNetSlabPullNPerM * std::sqrt(grid.area[i]);
                    if (mag > localPullCap) pull = pull * (localPullCap / mag);
                    const double cappedMag = std::min(mag, localPullCap);
                    // Apply deep-mantle slab resistance passively on LHS only (never multiplying basalTarget).
                    passiveDragScale[i] += (cappedMag * JulianYear)
                        / (grid.area[i] * BasalDrag * TerminalSlabSpeedMPerYear);
                }
                slabPull[i] = pull;
            }
        });
    }

    flow.flux.resize(grid.edges.size());
    double lidIntegral = 0.0, area = 0.0;
    for (int i = 0; i < n; ++i) {
        lidIntegral += cachedLid[i] * grid.area[i];
        area += grid.area[i];
    }
    planet.state.lithosphereM = lidIntegral / area;
    if (lidIntegral <= 0.0) return flow;

    auto& geometry = planet.tectonics.lidGeometry;
    if (!geometry) geometry = prepareLidMomentumGeometry(grid, workers);
    ws.lengthSquared.resize(nSize);
    auto& lengthSquared = ws.lengthSquared;

    // Shared damped Picard viscoplastic loop (Rudi et al. 2020; Bercovici & Ricard 2014).
    const auto runPicard = [&](const IcoGrid& solveGrid, const LidMomentumGeometry& solveGeo,
                               std::span<const double> lidIn, std::span<const Vec3> targetIn,
                               std::span<const LidColumnStress> stressIn, std::span<const Vec3> pullIn,
                               std::span<const double> dragIn, std::span<const double> passiveIn,
                               std::span<const LidStrengthProfile> profilesIn,
                               std::vector<Vec3>& velOut, std::vector<LidStrain>& ratesOut,
                               std::vector<double>& lenSqOut, std::vector<double>& updBuf,
                               std::vector<Vec3>& bestVelBuf, std::vector<LidStrain>& bestRatesBuf,
                               std::vector<double>& bestLenBuf) {
        const int sn = solveGrid.cells;
        const size_t snSize = size_t(sn);
        auto solveCells = [&](auto&& fn) {
            if (workers && sn >= 4096) workers->parallelFor(sn, fn, 2048);
            else fn(0, sn);
        };
        const auto& forcing = prepareLidMomentumForcing(solveGrid, lidIn, targetIn, stressIn,
                                                        pullIn, solveGeo, dragIn, workers, passiveIn);
        lenSqOut.resize(snSize);
        updBuf.resize(snSize);
        double bestError = std::numeric_limits<double>::infinity();
        constexpr int SolveBudget = 6;
        for (int pass = 0; pass <= SolveBudget; ++pass) {
            solveCells([&](int begin, int end) {
                for (int i = begin; i < end; ++i) {
                    const double thickness = lidIn[size_t(i)];
                    if (thickness <= 0.0) { updBuf[size_t(i)] = 0.0; continue; }
                    const double visc = lidViscosityForStrain(profilesIn[size_t(i)], ratesOut[size_t(i)].strain / JulianYear);
                    updBuf[size_t(i)] = thickness * visc / BasalDrag;
                }
            });
            if (pass > 0) {
                const double error = lidMomentumForceErrorPrepared(solveGrid, updBuf, velOut, workers,
                                                                   solveGeo, forcing);
                if (error <= 1.0) {
                    lenSqOut.swap(updBuf);
                    break;
                }
                if (pass == 1 || error < bestError) {
                    bestError = error;
                    bestVelBuf.assign(velOut.begin(), velOut.end());
                    bestRatesBuf.assign(ratesOut.begin(), ratesOut.end());
                    bestLenBuf.assign(updBuf.begin(), updBuf.end());
                }
                if (pass == SolveBudget) {
                    velOut.swap(bestVelBuf);
                    ratesOut.swap(bestRatesBuf);
                    lenSqOut.swap(bestLenBuf);
                    break;
                }
                solveCells([&](int begin, int end) {
                    for (int i = begin; i < end; ++i) {
                        if (lenSqOut[size_t(i)] > 0.0 && updBuf[size_t(i)] > 0.0)
                            updBuf[size_t(i)] = std::sqrt(lenSqOut[size_t(i)] * updBuf[size_t(i)]);
                    }
                });
            }
            lenSqOut.swap(updBuf);
            solveLidMomentumPrepared(solveGrid, lenSqOut, velOut, workers, ratesOut, solveGeo, forcing);
        }
    };

    const LidMomentumGeometry* const coarseGeo = lidMomentumCoarseGeometry(*geometry);
    if (coarseGeo) {
        // Multi-resolution plate mechanics (Brandt 1977; Watts 2001): on fine grids (L6+,
        // ~112 km), solve viscoplastic membrane velocities on the nested parent L-1 grid
        // (~223 km, matching lithospheric flexural scale) with conservative area-weighted
        // restriction and rigid-rotation-exact prolongation back to fine crust/surface cells.
        const IcoGrid& cGrid = lidMomentumGrid(*coarseGeo);
        const MgTransition& tr = lidMomentumCoarseTransition(*geometry);
        const int cn = cGrid.cells;
        const size_t cnSize = size_t(cn);
        ws.cLid.resize(cnSize);
        ws.cSurfaceK.resize(cnSize);
        ws.cBasalDragScale.resize(cnSize);
        ws.cPassiveDragScale.resize(cnSize);
        ws.cBasalTarget.resize(cnSize);
        ws.cColumnStress.resize(cnSize);
        if (hasPull) ws.cSlabPull.resize(cnSize);
        else ws.cSlabPull.clear();
        ws.cVelocity.resize(cnSize);
        ws.cRates.resize(cnSize);
        ws.cStrengthProfiles.resize(cnSize);
        constexpr double TerminalSlabSpeedMPerYear = 0.12;
        constexpr double MaxNetSlabPullNPerM = 3.5e12;
        auto coarseCells = [&](auto&& fn) {
            if (workers && cn >= 4096) workers->parallelFor(cn, fn, 2048);
            else fn(0, cn);
        };
        coarseCells([&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t cs = size_t(c);
                const Vec3 xc = cGrid.centre[cs];
                const double w0 = grid.area[cs];
                double wTotal = w0;
                const auto& vg = tr.vertexGather[cs];
                for (int k = 0; k < vg.deg; ++k) wTotal += 0.5 * grid.area[size_t(vg.midFine[k])];
                // Preserve open-magma boundaries: an open coarse vertex never bridges solid
                // membrane traction across a melt gap, and open neighbors never contribute
                // basal drag or target velocity to an adjacent solid plate.
                if (cachedLid[cs] <= 0.0) {
                    ws.cLid[cs] = 0.0;
                    ws.cSurfaceK[cs] = surfaceKelvin[cs];
                    // Keep strictly positive diagonal drag for SPD CG/multigrid while zeroing
                    // lid thickness, target velocity, column stress, and slab pull.
                    ws.cBasalDragScale[cs] = basalDragScale[cs];
                    ws.cPassiveDragScale[cs] = 0.0;
                    ws.cBasalTarget[cs] = {};
                    ws.cColumnStress[cs] = {};
                    if (hasPull) ws.cSlabPull[cs] = {};
                    ws.cVelocity[cs] = {};
                    ws.cRates[cs] = {};
                    ws.cStrengthProfiles[cs] = {};
                    continue;
                }
                double wSolid = w0;
                double lidSum = w0 * cachedLid[cs];
                double surfSum = w0 * surfaceKelvin[cs];
                double cratonSum = w0 * cellCratonCache[cs];
                double dmgSum = w0 * cellDamageCache[cs];
                double maxMidDmg = 0.0;
                const double d0 = w0 * basalDragScale[cs];
                double dragSum = d0;
                double passSum = w0 * passiveDragScale[cs];
                double potSum = w0 * columnStress[cs].potential;
                double bulkSum = w0 * columnStress[cs].bulkLengthSquared;
                double strainSum = w0 * rates[cs].strain;
                Vec3 forceSum = basalTarget[cs] * d0;
                Vec3 pullSum = hasPull ? slabPull[cs] : Vec3{};
                for (int k = 0; k < vg.deg; ++k) {
                    const size_t m = size_t(vg.midFine[k]);
                    if (cachedLid[m] <= 0.0) continue;
                    const double wm = 0.5 * grid.area[m];
                    const Vec3 xm = grid.centre[m];
                    const double dm = wm * basalDragScale[m];
                    wSolid += wm;
                    lidSum += wm * cachedLid[m];
                    surfSum += wm * surfaceKelvin[m];
                    cratonSum += wm * cellCratonCache[m];
                    dmgSum += wm * cellDamageCache[m];
                    maxMidDmg = std::max(maxMidDmg, cellDamageCache[m]);
                    dragSum += dm;
                    passSum += wm * passiveDragScale[m];
                    potSum += wm * columnStress[m].potential;
                    bulkSum += wm * columnStress[m].bulkLengthSquared;
                    strainSum += wm * rates[m].strain;
                    forceSum = forceSum + parallelTransport(basalTarget[m], xm, xc) * dm;
                    if (hasPull) pullSum = pullSum + parallelTransport(slabPull[m], xm, xc) * 0.5;
                }
                const double invSolid = 1.0 / wSolid;
                const double invTotal = 1.0 / wTotal;
                const double cLidVal = lidSum * invSolid;
                ws.cLid[cs] = cLidVal;
                ws.cSurfaceK[cs] = surfSum * invSolid;
                const double cCraton = cratonSum * invSolid;
                // Conservatively restrict total solid basal drag beta_c * A_c = sum(w_i * beta_i)
                // and total basal driving force beta_c * A_c * u_c = sum(w_i * beta_i * u_i).
                ws.cBasalDragScale[cs] = dragSum * invTotal;
                double cPassive = passSum * invTotal;
                Vec3 tgt = dragSum > 0.0 ? forceSum * (1.0 / dragSum) : Vec3{};
                ws.cBasalTarget[cs] = tgt - xc * dot(tgt, xc);
                ws.cColumnStress[cs] = {potSum * invSolid, bulkSum * invSolid};
                if (hasPull) {
                    Vec3 pull = pullSum - xc * dot(pullSum, xc);
                    const double mag = length(pull);
                    const double coarseCap = MaxNetSlabPullNPerM * std::sqrt(cGrid.area[cs]);
                    if (mag > coarseCap) {
                        pull = pull * (coarseCap / mag);
                        cPassive = std::min(cPassive, (coarseCap * JulianYear)
                            / (cGrid.area[cs] * BasalDrag * TerminalSlabSpeedMPerYear));
                    }
                    ws.cSlabPull[cs] = pull;
                }
                ws.cPassiveDragScale[cs] = cPassive;
                ws.cVelocity[cs] = planet.velocity[cs];
                const double meanStrain = strainSum * invSolid;
                ws.cRates[cs] = {meanStrain > 0.0 ? meanStrain : 1.0e-15 * JulianYear, 0.0};
                // Preserve localized fault compliance across coarse cells (Reuss-style lower bound).
                const double cDmg = std::max({dmgSum * invSolid, cellDamageCache[cs], 0.85 * maxMidDmg});
                ws.cStrengthProfiles[cs] = prepareLidStrengthProfile(ws.cSurfaceK[cs], cLidVal, friction, cCraton, cDmg);
            }
        });
        runPicard(cGrid, *coarseGeo, ws.cLid, ws.cBasalTarget, ws.cColumnStress, ws.cSlabPull,
                  ws.cBasalDragScale, ws.cPassiveDragScale, ws.cStrengthProfiles,
                  ws.cVelocity, ws.cRates, ws.cLengthSquared, ws.cUpdated,
                  ws.cBestVelocity, ws.cBestRates, ws.cBestLengths);
        // Rigid-rotation-exact prolongation (omega x x preserved to machine precision).
        cells([&](int begin, int end) {
            const int cEnd = std::min(end, cn);
            for (int i = begin; i < cEnd; ++i) {
                planet.velocity[size_t(i)] = cachedLid[size_t(i)] > 0.0 ? ws.cVelocity[size_t(i)] : Vec3{};
            }
            const int mStart = std::max(begin, cn);
            for (int i = mStart; i < end; ++i) {
                const size_t is = size_t(i);
                if (cachedLid[is] <= 0.0) { planet.velocity[is] = {}; continue; }
                const auto& mp = tr.midpoints[size_t(i - cn)];
                const double invNorm = 1.0 / length(grid.centre[size_t(mp.u)] + grid.centre[size_t(mp.v)]);
                Vec3 v = (ws.cVelocity[size_t(mp.u)] + ws.cVelocity[size_t(mp.v)]) * invNorm;
                planet.velocity[is] = v - grid.centre[is] * dot(v, grid.centre[is]);
            }
        });
        recoverLidStrain(grid, cachedLid, planet.velocity, rates, *geometry, workers);
        cells([&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = cachedLid[size_t(i)];
                if (thickness <= 0.0) { lengthSquared[size_t(i)] = 0.0; continue; }
                const double visc = lidViscosityForStrain(strengthProfiles[size_t(i)], rates[size_t(i)].strain / JulianYear);
                lengthSquared[size_t(i)] = thickness * visc / BasalDrag;
            }
        });
    } else {
        runPicard(grid, *geometry, cachedLid, basalTarget, columnStress, slabPull,
                  basalDragScale, passiveDragScale, strengthProfiles,
                  planet.velocity, rates, lengthSquared, ws.updated,
                  ws.bestVelocity, ws.bestRates, ws.bestLengths);
    }

    if (!coarseGeo) ws.plasticFrac.assign(nSize, 0.0);
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = cachedLid[i];
            if (thickness <= 0.0) continue;
            const auto [strain, shear] = rates[i];
            planet.strainRate[i] = float(strain);
            planet.shearRate[i] = float(shear);
            planet.viscosity[i] = float(lengthSquared[i] * BasalDrag / (thickness * LithosphereViscosity));
            const double plasticStrain = lidPlasticStrainForStrain(strengthProfiles[i], strain / JulianYear);
            if (!coarseGeo)
                ws.plasticFrac[i] = strain > 0.0 ? std::clamp(plasticStrain * JulianYear / strain, 0.0, 1.0) : 0.0;
            const double damageRate = plasticStrain * JulianYear * (1.0 - planet.magmaShare[i]) / 0.12;
            const double recoveryRate = lidDamageRecoveryPerYear(surfaceKelvin[i]);
            const double rate = damageRate + recoveryRate;
            const double equilibrium = damageRate / rate;
            const double old = planet.tectonics.damage[i];
            planet.tectonics.damage[i] = float(equilibrium + (old - equilibrium) * exact::exp(-rate * dtYears));
        }
    });

    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const IcoEdge& edge = grid.edges[e];
            if (cachedLid[size_t(edge.left)] <= 0.0 || cachedLid[size_t(edge.right)] <= 0.0) continue;
            const Vec3 mid = normalized(grid.centre[edge.left] + grid.centre[edge.right]);
            const Vec3 left = parallelTransport(planet.velocity[edge.left], grid.centre[edge.left], mid);
            const Vec3 right = parallelTransport(planet.velocity[edge.right], grid.centre[edge.right], mid);
            const double areaFlux = 0.5 * dot(left + right, edge.normal) * edge.length;
            const double solid = 1.0 - std::max(planet.magmaShare[edge.left], planet.magmaShare[edge.right]);
            flow.flux[e] = areaFlux * solid;
        }
    };
    const int edges = int(grid.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, projectFlux, 2048);
    else projectFlux(0, edges);
    if (dtYears > 0.0) {
        flow.compression.resize(grid.edges.size());
        flow.localizedClosing.resize(grid.edges.size());
        if (coarseGeo) {
            // Linear prolongation makes triangle strain piecewise-constant across the 4
            // fine sub-triangles of each coarse triangle, which would zero a fine-grid
            // bridge-vs-flank contrast. Evaluate fault localization on the coarse L-1
            // mechanical grid and scatter to the 4 exact parallel fine edges per coarse edge.
            const IcoGrid& cGrid = lidMomentumGrid(*coarseGeo);
            const MgTransition& tr = lidMomentumCoarseTransition(*geometry);
            const int cn = cGrid.cells;
            ws.cPlasticFrac.assign(size_t(cn), 0.0);
            auto coarseCells = [&](auto&& fn) {
                if (workers && cn >= 4096) workers->parallelFor(cn, fn, 2048);
                else fn(0, cn);
            };
            coarseCells([&](int begin, int end) {
                for (int c = begin; c < end; ++c) {
                    const size_t cs = size_t(c);
                    if (ws.cLid[cs] <= 0.0) continue;
                    const double strain = ws.cRates[cs].strain;
                    if (strain <= 0.0) continue;
                    const double plasticStrain = lidPlasticStrainForStrain(ws.cStrengthProfiles[cs], strain / JulianYear);
                    ws.cPlasticFrac[cs] = std::clamp(plasticStrain * JulianYear / strain, 0.0, 1.0);
                }
            });
            ws.cCompression.resize(cGrid.edges.size());
            ws.cLocalizedClosing.resize(cGrid.edges.size());
            lidContactCompression(cGrid, ws.cLengthSquared, ws.cVelocity, ws.cCompression, *coarseGeo, workers,
                                  ws.cPlasticFrac, ws.cLocalizedClosing);
            lidContactCompression(grid, lengthSquared, planet.velocity, flow.compression, *geometry, workers);
            const int cEdges = int(cGrid.edges.size());
            const auto scatterLocalized = [&](int begin, int end) {
                for (int ce = begin; ce < end; ++ce) {
                    const double halfRate = 0.5 * ws.cLocalizedClosing[size_t(ce)];
                    const auto& g = tr.edgeGather[size_t(ce)];
                    flow.localizedClosing[size_t(g.edgeUM)] = halfRate;
                    flow.localizedClosing[size_t(g.edgeVM)] = halfRate;
                    flow.localizedClosing[size_t(g.wing[0].edgeUW_VW)] = halfRate;
                    flow.localizedClosing[size_t(g.wing[1].edgeUW_VW)] = halfRate;
                }
            };
            if (workers && cEdges >= 4096) workers->parallelFor(cEdges, scatterLocalized, 2048);
            else scatterLocalized(0, cEdges);
        } else {
            lidContactCompression(grid, lengthSquared, planet.velocity, flow.compression, *geometry, workers,
                                  ws.plasticFrac, flow.localizedClosing);
        }
    }
    return flow;
}

} // namespace derivean::sim
