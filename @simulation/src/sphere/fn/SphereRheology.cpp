// Viscoplastic sheet rheology, Picard viscosity update and face-flux projection
// share one mechanical step (390 lines).
#include "sphere/fn/SphereRheology.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/LidMomentum.hpp"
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
    std::vector<LidStrengthProfile> strengthProfiles;
    std::vector<uint32_t> pathStart;
    std::vector<double> lengthSquared, updated;
    std::vector<Vec3> bestVelocity;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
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
    // Effective lithospheric Byerlee friction: dry stagnant-lid ~0.12 vs wet
    // mobile-lid oceanic ~0.022 (Tackley 2000, Fig. 3; Coltice et al. 2019;
    // Moresi & Solomatov 1998). Fault damage in LidStrength lowers mature plate
    // boundaries by 85% to ~0.0033 (Gao & Wang 2014; Bercovici & Ricard 2014).
    const double friction = std::lerp(0.12, 0.022, wetness);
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
    ws.strengthProfiles.resize(nSize);
    auto& basalDragScale = ws.basalDragScale;
    auto& passiveDragScale = ws.passiveDragScale;
    auto& cachedLid = ws.cachedLid;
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
            if (thickness > 0.0) {
                const double cellDamage = activeTrenchDonor[size_t(i)]
                    ? std::max(0.85, double(planet.tectonics.damage[i]))
                    : double(planet.tectonics.damage[i]);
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
    const auto& forcing = prepareLidMomentumForcing(grid, cachedLid, basalTarget, columnStress,
                                                    slabPull, *geometry, basalDragScale, workers,
                                                    passiveDragScale);
    ws.lengthSquared.resize(nSize);
    ws.updated.resize(nSize);
    auto& lengthSquared = ws.lengthSquared;
    auto& updated = ws.updated;
    auto& bestVelocity = ws.bestVelocity;
    auto& bestRates = ws.bestRates;
    auto& bestLengths = ws.bestLengths;
    double bestError = std::numeric_limits<double>::infinity();
    // Damped Picard updates keep the membrane solves symmetric and prevent
    // oscillation near the frictional yield plateau (Rudi et al. 2020).
    // Grain/fault damage weakens both creep viscosity and frictional resistance
    // (Bercovici & Ricard 2014), localizing strain into narrow plate boundaries.
    constexpr int SolveBudget = 4;
    for (int pass = 0; pass <= SolveBudget; ++pass) {
        cells([&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = cachedLid[i];
                if (thickness <= 0.0) { updated[i] = 0.0; continue; }
                const double visc = lidViscosityForStrain(strengthProfiles[i], rates[i].strain / JulianYear);
                updated[i] = thickness * visc / BasalDrag;
            }
        });
        if (pass > 0) {
            // Check forces with the constitutive response to the current
            // velocity. A small residual of the previous linear solve alone
            // does not establish balance near the frictional plateau.
            const double error = lidMomentumForceErrorPrepared(grid, updated, planet.velocity, workers,
                                                               *geometry, forcing);
            if (error <= 1.0) {
                lengthSquared.swap(updated);
                break;
            }
            if (pass == 1 || error < bestError) {
                bestError = error;
                bestVelocity.assign(planet.velocity.begin(), planet.velocity.end());
                bestRates.assign(rates.begin(), rates.end());
                bestLengths.assign(updated.begin(), updated.end());
            }
            if (pass == SolveBudget) {
                // Use the closest iterate within the regional step budget.
                // The accepted viscosity and strain must describe that iterate.
                planet.velocity.swap(bestVelocity);
                rates.swap(bestRates);
                lengthSquared.swap(bestLengths);
                break;
            }
            // Log-space damping between previous and evaluated effective viscosity
            // stabilizes shear-band localization without sacrificing symmetry.
            cells([&](int begin, int end) {
                for (int i = begin; i < end; ++i) {
                    if (lengthSquared[i] > 0.0 && updated[i] > 0.0)
                        updated[i] = std::sqrt(lengthSquared[i] * updated[i]);
                }
            });
        }
        lengthSquared.swap(updated);
        solveLidMomentumPrepared(grid, lengthSquared, planet.velocity, workers, rates, *geometry, forcing);
    }

    std::vector<double> plasticFrac(nSize, 0.0);
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = cachedLid[i];
            if (thickness <= 0.0) continue;
            const auto [strain, shear] = rates[i];
            planet.strainRate[i] = float(strain);
            planet.shearRate[i] = float(shear);
            planet.viscosity[i] = float(lengthSquared[i] * BasalDrag / (thickness * LithosphereViscosity));
            const double plasticStrain = lidPlasticStrainForStrain(strengthProfiles[i], strain / JulianYear);
            plasticFrac[i] = strain > 0.0 ? std::clamp(plasticStrain * JulianYear / strain, 0.0, 1.0) : 0.0;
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
        lidContactCompression(grid, lengthSquared, planet.velocity, flow.compression, *geometry, workers,
                              plasticFrac, flow.localizedClosing);
    }
    return flow;
}

} // namespace derivean::sim
