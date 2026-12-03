// Cohesive viscoplastic sheet rheology (904 lines): column prep, slab pull, Eisenstat-Walker
// Anderson-accelerated Picard with lazy GMG reuse, Bercovici-Ricard damage and face-flux projection.
#include "sphere/fn/SphereRheology.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/constant/Mantle.hpp"
#include "sphere/fn/CrustHydration.hpp"
#include "sphere/fn/LidBlock.hpp"
#include "sphere/fn/LidMomentum.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereProfile.hpp"
#include "sphere/fn/SphereSubduction.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::sim {

struct SphereRheologyWorkspace {
    static constexpr int MaxAnderson = 6;
    static constexpr int GramEntries = MaxAnderson + (MaxAnderson * (MaxAnderson + 1)) / 2;
    LidMomentumWorkspacePtr lidWs;
    std::vector<double> surfaceKelvin;
    std::vector<double> localMantleK;
    std::vector<LidStrain> rates;
    std::vector<Vec3> basalTarget;
    std::vector<LidColumnStress> columnStress;
    std::vector<Vec3> slabPull;
    std::vector<double> basalDragScale;
    std::vector<double> passiveDragScale;
    std::vector<double> triCompliance;
    std::vector<double> donorStressGuide;
    std::vector<double> cachedLid;
    std::vector<LidStrengthMeta> strengthMeta;
    std::vector<LidStrengthLayers> strengthLayers;
    std::vector<uint32_t> pathStart;
    std::vector<double> lengthSquared, updated;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
    std::vector<double> plasticFrac;
    std::vector<float> damageScratch;
    std::vector<uint8_t> damageActive;
    std::vector<std::array<float, MaxAnderson>> aaX;
    std::vector<std::array<float, MaxAnderson>> aaF;
    std::vector<double> aaLogX, aaPrevX, aaPrevF;
    std::vector<uint8_t> aaActive;
    std::vector<std::array<double, GramEntries>> gramBlocks;
    std::vector<double> deltaSqBlocks;
    bool anyContinentalRiftCandidate{false};
};

void SphereRheologyWorkspaceDeleter::operator()(SphereRheologyWorkspace* ws) const noexcept {
    delete ws;
}

SphereRheologyWorkspacePtr makeSphereRheologyWorkspace() {
    auto ws = SphereRheologyWorkspacePtr(new SphereRheologyWorkspace());
    ws->lidWs = makeLidMomentumWorkspace();
    return ws;
}

namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

LidColumnStress columnStressFromLoad(const SpherePlanet& planet, int cell, const SphereColumnLoad& load,
                                     double thicknessM) {
    const double potential = load.potential * JulianYear / BasalDrag;
    // Linearized crustal thickening restoring stiffness dG/dln(h_c) (England & McKenzie 1982;
    // Ghosh et al. 2009; Hughes 2000 §4.2, credits/planet.md): evaluated at a fixed physical
    // isostatic relaxation horizon (0.5 Myr, strictly independent of dtYears and mesh CFL).
    // Brittle-plastic fault damage smoothly relaxes bulk resistance on solid lithosphere
    // without a discontinuous 22 km cliff, mitigating P1 volumetric locking while preserving
    // monotone explicit-GPE stability on thin lava ridges.
    constexpr double ReferenceCompressionYears = 0.50 * Myr;
    const double mobile = 1.0 - planet.magmaShare[size_t(cell)];
    const double restoring = load.restoringPotential * JulianYear / BasalDrag;
    double faultBulkCompliance = 1.0;
    if (thicknessM > 0.0 && planet.tectonics.damage.size() == size_t(planet.grid->cells)) {
        const double area = planet.grid->area[size_t(cell)];
        const double lavaM = (!planet.magmaticCrust.empty() && area > 0.0)
            ? planet.magmaticCrust[size_t(cell)].lava.volume / area : 0.0;
        const double solidGate = std::clamp(thicknessM / 40'000.0, 0.0, 1.0)
                               * std::clamp(1.0 - lavaM / 2'000.0, 0.0, 1.0);
        const double dmg = std::clamp(double(planet.tectonics.damage[size_t(cell)]), 0.0, 1.0);
        faultBulkCompliance = 1.0 / (1.0 + 3.0 * solidGate * dmg);
    }
    return {potential, ReferenceCompressionYears * mobile * faultBulkCompliance * std::max(0.0, restoring)};
}

Vec3 parallelTransport(Vec3 v, Vec3 from, Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

double extensionShareFor(const LidStrain& r) {
    if (!(r.strain > 1.0e-18)) return 0.5;
    return std::clamp(0.5 + 0.5 * (r.divergence / r.strain), 0.0, 1.0);
}

template <size_t N>
bool solveSmallLeastSquares(int m, std::array<std::array<double, N>, N> A,
                            std::array<double, N> b, std::array<double, N>& x) {
    for (int col = 0; col < m; ++col) {
        int piv = col;
        double best = std::abs(A[size_t(col)][size_t(col)]);
        for (int row = col + 1; row < m; ++row) {
            const double v = std::abs(A[size_t(row)][size_t(col)]);
            if (v > best) { best = v; piv = row; }
        }
        if (!(best > 1.0e-18)) return false;
        if (piv != col) {
            std::swap(A[size_t(col)], A[size_t(piv)]);
            std::swap(b[size_t(col)], b[size_t(piv)]);
        }
        const double invDiag = 1.0 / A[size_t(col)][size_t(col)];
        for (int row = col + 1; row < m; ++row) {
            const double f = A[size_t(row)][size_t(col)] * invDiag;
            for (int k = col + 1; k < m; ++k) A[size_t(row)][size_t(k)] -= f * A[size_t(col)][size_t(k)];
            b[size_t(row)] -= f * b[size_t(col)];
        }
    }
    for (int row = m - 1; row >= 0; --row) {
        double rhs = b[size_t(row)];
        for (int k = row + 1; k < m; ++k) rhs -= A[size_t(row)][size_t(k)] * x[size_t(k)];
        x[size_t(row)] = rhs / A[size_t(row)][size_t(row)];
    }
    return true;
}

template <class Work>
void forCells(int n, Workers* workers, const Work& fn) {
    if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
    else fn(0, n);
}

void prepareColumnsAndProfiles(SpherePlanet& planet, double dtYears, LidHeat lidHeat,
                               Workers* workers, LidFlow& flow, SphereRheologyWorkspace& ws) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const size_t nSize = size_t(n);
    ws.surfaceKelvin.resize(nSize);
    ws.localMantleK.resize(nSize);
    ws.rates.assign(nSize, LidStrain{});
    ws.basalTarget.resize(nSize);
    ws.columnStress.resize(nSize);
    const bool hasUnderthrust = !planet.tectonics.underthrust.empty();
    const bool hasDeepPull = !planet.tectonics.slabPullMass.empty();
    const bool hasPull = hasDeepPull || hasUnderthrust;
    if (hasPull) ws.slabPull.assign(nSize, Vec3{});
    else ws.slabPull.clear();
    if (hasUnderthrust) flow.openedCells.assign(nSize, 0);
    else flow.openedCells.clear();
    flow.columnLoads.resize(nSize);

    const double seconds = dtYears * JulianYear;
    double lidEnergy = 0.0;
    if (lidHeat.meanEnergy != 0.0 && lidHeat.boundaryM > 0.0) {
        double conductance = 0.0, area = 0.0;
        for (int i = 0; i < n; ++i) {
            conductance += grid.area[size_t(i)] / std::max(lidHeat.boundaryM, lithosphereDepthAt(planet, size_t(i)));
            area += grid.area[size_t(i)];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
    }

    const MantleSampleCache mantleCache = prepareMantleSampleCache(planet.mantle);
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const MantleSample mantle = sampleMantleAt(planet.mantle, grid.centre[size_t(i)],
                                                       (*planet.mantleCellSamples)[size_t(i)], mantleCache);
            const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * mantle.temp;
            const double ambientK = planet.state.mantlePotentialKelvin + mantle.temp;
            ws.surfaceKelvin[size_t(i)] = localSurface;
            ws.localMantleK[size_t(i)] = ambientK;
            const double melt = primordialMeltFraction(localSurface);
            const double priorThickness = lithosphereDepthAt(planet, size_t(i));
            const double energy = lidEnergy != 0.0 ? lidEnergy / std::max(lidHeat.boundaryM, priorThickness) : 0.0;
            stepSphereLid(planet, size_t(i), localSurface, energy, seconds, ambientK, mantle.temp);
            planet.mantleTemp[size_t(i)] = float(mantle.temp);
            planet.magmaShare[size_t(i)] = float(melt);
            if (melt > 0.35) planet.meltTime[size_t(i)] = float(planet.time);

            const double thickness = lithosphereDepthAt(planet, size_t(i));
            ws.basalTarget[size_t(i)] = mantle.velocity;
            if (!ws.slabPull.empty() && (priorThickness <= 0.0 || thickness <= 0.0)) {
                if (hasDeepPull) planet.tectonics.slabPullMass[size_t(i)] = {};
                if (hasUnderthrust) flow.openedCells[size_t(i)] = 1;
            }
            if (thickness <= 0.0) {
                planet.velocity[size_t(i)] = {};
                planet.divergence[size_t(i)] = planet.shearRate[size_t(i)] = planet.strainRate[size_t(i)] = 0.0f;
                planet.viscosity[size_t(i)] = 0.0f;
                ws.columnStress[size_t(i)] = {};
                flow.columnLoads[size_t(i)] = {};
            } else {
                const auto load = sphereColumnLoadAt(planet, size_t(i));
                flow.columnLoads[size_t(i)] = load;
                ws.columnStress[size_t(i)] = columnStressFromLoad(planet, i, load, thickness);
                ws.rates[size_t(i)].strain = priorThickness > 0.0 ? double(planet.strainRate[size_t(i)]) : 1.0e-15 * JulianYear;
                ws.rates[size_t(i)].divergence = priorThickness > 0.0 ? double(planet.divergence[size_t(i)]) : 0.0;
            }
        }
    });

    ws.basalDragScale.resize(nSize);
    ws.passiveDragScale.assign(nSize, 0.0);
    ws.triCompliance.assign(grid.triangles.size(), 1.0);
    ws.donorStressGuide.assign(nSize, 0.0);
    ws.cachedLid.resize(nSize);
    ws.strengthMeta.resize(nSize);
    ws.strengthLayers.resize(nSize);

    // Smooth inter-plate megathrust interface compliance computed directly from Gao & Wang (2014)
    // megathrust shear stress (~15 MPa at 5e-15 s^-1 -> MegathrustViscosityPaS = 1.5e21 Pa s)
    // over MaximumLithosphereViscosity (Flesch et al. 2000; Rudi et al. 2020). Ramps smoothly
    // from 0.05 to 1.0 of the donor plate's physical trench-hinge resistance (Lallemand et al.
    // 2008; Conrad & Hager 1999) so slab pull drives the trailing oceanic stress guide rather
    // than tearing a 1-cell back-trench dipole (Conrad & Lithgow-Bertelloni 2002; Schellart 2004).
    constexpr double MegathrustCompliance = MegathrustViscosityPaS / MaximumLithosphereViscosity;
    const double logMegathrustCompliance = exact::log(MegathrustCompliance);
    const auto applyMegathrust = [&](int donor, const IcoEdge& edge, double pullKg) {
        if (donor < 0 || !(edge.length > 0.0) || !(pullKg > 0.0)) return;
        const double donorLid = lithosphereDepthAt(planet, size_t(donor));
        if (!(donorLid > 0.0)) return;
        const double hingeForceNPerM = slabHingeResistanceNPerM(
            effectiveElasticThicknessM(planet, size_t(donor), false), donorLid);
        if (!(hingeForceNPerM > 0.0)) return;
        const double pullForceNPerM = (pullKg / edge.length) * Gravity * SlabDescent;
        const double onsetForceNPerM = 0.05 * hingeForceNPerM;
        if (pullForceNPerM <= onsetForceNPerM) return;
        const double ramp = std::clamp((pullForceNPerM - onsetForceNPerM) / (0.95 * hingeForceNPerM), 0.0, 1.0);
        // Geometric (log-viscosity) composite compliance c = (eta_mega / eta_plate)^ramp transitions
        // smoothly by one decade per third of hinge resistance without a low-pull cliff, while
        // synchronizing donorStressGuide = 1 - c so slab pull drives the trailing oceanic plate
        // rather than tearing a 1-cell back-trench dipole (Zhong & Gurnis 1996; Gao & Wang 2014).
        const double c = exact::exp(ramp * logMegathrustCompliance);
        ws.triCompliance[size_t(edge.triA)] = std::min(ws.triCompliance[size_t(edge.triA)], c);
        ws.triCompliance[size_t(edge.triB)] = std::min(ws.triCompliance[size_t(edge.triB)], c);
        ws.donorStressGuide[size_t(donor)] = std::max(ws.donorStressGuide[size_t(donor)], 1.0 - c);
    };
    if (hasUnderthrust) {
        for (const auto& p : planet.tectonics.underthrust)
            applyMegathrust(p.donor, grid.edges[size_t(p.edge)], p.path.signedAttachedKg);
    }
    if (hasDeepPull) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[size_t(i)];
            for (uint8_t k = 0; k < deg; ++k)
                applyMegathrust(i, grid.edges[size_t(grid.cellEdges[size_t(i)][k])],
                                planet.tectonics.slabPullMass[size_t(i)][k]);
        }
    }

    const bool planetHasOcean = planet.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double globalTempDrag = std::clamp(approx::cbrt(refMantleViscRatio), 0.35, 3.0);
    const double minLidMaxVisc = 100.0 * (BulkMantleRefViscosity * refMantleViscRatio);
    constexpr double SaturatedHydratedWaterM = CrustHydrationDepthM * BasaltDensity
        * HydratedBasaltWaterFraction / LiquidEquivalentDensity;
    const bool hasDamage = planet.tectonics.damage.size() == nSize;
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == nSize;
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool hasElevation = !planet.elevation.empty();
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double craton = cratonShareAt(planet, size_t(i));
            const double ambientK = ws.localMantleK[size_t(i)];
            const double thickness = lithosphereDepthAt(planet, size_t(i));
            // Lateral thermal + cratonic keel drag contrast bounded to ~2-3x Earth continental keel
            // coupling (Paulson & Richards 2009; Conrad & Lithgow-Bertelloni 2006, credits/planet.md),
            // using AsthenosphereBaseM (410 km > MaxLithosphereDepthM = 300 km) so deep cratons stay valid.
            const double lateralRatio = mantleSolidViscosityRatio(ambientK) / refMantleViscRatio;
            const double boundedLateralDrag = std::clamp(approx::cbrt(lateralRatio), 0.45, 1.8);
            const double channelScale = std::clamp(
                (AsthenosphereBaseM - 80'000.0) / std::max(AsthenosphereBaseM - MaxLithosphereDepthM, AsthenosphereBaseM - thickness),
                0.75, 2.8);
            ws.basalDragScale[size_t(i)] = globalTempDrag * std::clamp(boundedLateralDrag * channelScale, 0.35, 3.2);
            ws.cachedLid[size_t(i)] = thickness;
            if (thickness > 0.0) {
                const double cellDamage = hasDamage ? std::clamp(double(planet.tectonics.damage[size_t(i)]), 0.0, 1.0) : 0.0;
                const double localMarine = (planetHasOcean && hasElevation) ? marineLevelAt(planet, size_t(i)) : DryWaterLevel;
                double coastalWet = 0.0;
                if (planetHasOcean && hasElevation) {
                    if (localMarine != DryWaterLevel) {
                        const double subDepth = std::max(0.0, localMarine - double(planet.elevation[size_t(i)]));
                        coastalWet = std::clamp((subDepth + 400.0) / 800.0, 0.5, 1.0);
                    } else if (planet.seaLevel > DryWaterLevel * 0.5) {
                        const double aboveSea = double(planet.elevation[size_t(i)]) - planet.seaLevel;
                        if (aboveSea >= 0.0) coastalWet = std::clamp((400.0 - aboveSea) / 800.0, 0.0, 0.5);
                    }
                }
                const double hydratedM = hasAltered
                    ? (planet.alteredCrust[size_t(i)].shallowWater + planet.alteredCrust[size_t(i)].buriedWater) / grid.area[size_t(i)]
                    : 0.0;
                const double alteredHydration = planetHasOcean
                    ? std::clamp(hydratedM / SaturatedHydratedWaterM, 0.25 * (1.0 - craton), 1.0) : 0.0;
                const double localHydration = std::max(coastalWet, alteredHydration);
                // Effective compressional Byerlee friction: dry continental interiors ~0.55
                // (Byerlee 1978; Kohlstedt et al. 1995) vs intact hydrated oceanic interiors ~0.25
                // under hydrostatic pore pressure (exact Byerlee-Anderson ratio ~0.320 in extension),
                // while active plate-boundary faults weaken down to MinFaultFriction = 0.04.
                const double localFriction = flerp(0.55, 0.25, localHydration);
                const double felsicM = planet.felsic[size_t(i)] / grid.area[size_t(i)];
                const double guideScale = 1.0 - ws.donorStressGuide[size_t(i)];
                const double effDamage = cellDamage * guideScale;
                const double faultFloor = std::min(1.0, MinFaultFriction / std::max(MinFaultFriction, localFriction));
                const double rawInherited = hasFaultSlip
                    ? std::max(faultFloor, inheritedFaultStrengthShare(double(planet.tectonics.faultPlasticSlipM[size_t(i)])))
                    : 1.0;
                const double inheritedFault = flerp(1.0, rawInherited, guideScale);
                const double localAnomalyK = std::max(0.0, ws.localMantleK[size_t(i)] - planet.state.mantlePotentialKelvin);
                prepareLidStrengthProfileInto(
                    ws.surfaceKelvin[size_t(i)], thickness, localFriction,
                    ws.strengthMeta[size_t(i)], ws.strengthLayers[size_t(i)],
                    craton, effDamage, ambientK, felsicM, minLidMaxVisc, inheritedFault, localAnomalyK);
            } else {
                ws.strengthMeta[size_t(i)] = {};
            }
        }
    });
}

void computeSlabPull(const SpherePlanet& planet, const LidFlow& flow, Workers* workers, SphereRheologyWorkspace& ws) {
    if (ws.slabPull.empty()) return;
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const auto& paths = planet.tectonics.underthrust;
    const auto& mass = planet.tectonics.slabPullMass;
    ws.pathStart.assign(size_t(n) + 1, 0);
    for (const auto& p : paths) ++ws.pathStart[size_t(p.donor) + 1];
    for (int i = 0; i < n; ++i) ws.pathStart[size_t(i + 1)] += ws.pathStart[size_t(i)];
    const double bulkViscRatio = std::max(1.0e-3, mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    // Free-sinking terminal slab speed (~15 cm/yr at modern Tp, capped at 21 cm/yr in hot Archean;
    // Goes et al. 2008; Schellart 2004, credits/planet.md) prevents runaway Archean speeds without
    // cancelling slab pull at modern plate speeds.
    const double terminalSlabSpeed = std::clamp(0.15 / approx::cbrt(bulkViscRatio * bulkViscRatio), 0.005, 0.21);

    forCells(n, workers, [&](int begin, int end) {
        // Net horizontal slab-pull ceiling (MaxNetSlabPullNPerM = 5.3 TN/m from SphereSlabPath.hpp;
        // Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Schellart 2004; Turcotte & Schubert 2014).
        constexpr double forcePerMass = SlabStressGuideEfficiency * Gravity;
        const bool hasMass = !mass.empty();
        for (int i = begin; i < end; ++i) {
            const uint32_t pBegin = ws.pathStart[size_t(i)], pEnd = ws.pathStart[size_t(i + 1)];
            if ((!hasMass && pBegin == pEnd) || ws.cachedLid[size_t(i)] <= 0.0
                || (!flow.openedCells.empty() && flow.openedCells[size_t(i)])) continue;
            const double localPullCapNPerM = MaxNetSlabPullNPerM;
            std::array<double, 6> attached{};
            bool anyAttached = false;
            if (hasMass) {
                attached = mass[size_t(i)];
                for (int k = 0; k < grid.degree[size_t(i)]; ++k) anyAttached |= attached[k] > 0.0;
            }
            for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                const auto& c = paths[pi];
                const auto& edge = grid.edges[size_t(c.edge)];
                const int other = edge.left == i ? edge.right : edge.left;
                for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                    if (grid.neighbors[size_t(i)][k] == other) {
                        attached[k] += c.path.signedAttachedKg;
                        anyAttached = true;
                        break;
                    }
                }
            }
            if (!anyAttached) continue;
            const Vec3 centre = grid.centre[size_t(i)];
            Vec3 pull{};
            double totalPullMagN = 0.0;
            for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                if (attached[k] == 0.0) continue;
                const int neighbor = grid.neighbors[size_t(i)][k];
                const double edgeLen = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                const Vec3 toward = grid.centre[size_t(neighbor)] - centre * dot(grid.centre[size_t(neighbor)], centre);
                const double span = length(toward);
                if (span > 0.0) {
                    const double rawPullN = attached[k] * forcePerMass;
                    const double cappedPullN = std::clamp(rawPullN, -localPullCapNPerM * edgeLen, localPullCapNPerM * edgeLen);
                    pull = pull + toward * (cappedPullN / span);
                    if (cappedPullN > 0.0) totalPullMagN += cappedPullN;
                }
            }
            if (totalPullMagN > 0.0) {
                const double slabDrag = (totalPullMagN * JulianYear) / (terminalSlabSpeed * grid.area[size_t(i)] * BasalDrag);
                ws.passiveDragScale[size_t(i)] = slabDrag;
            }
            ws.slabPull[size_t(i)] = pull;
        }
    });
}

// Returns true when ws.lidWs->tangentVelocity and triStrain match the final committed velocity.
bool runAndersonPicard(SpherePlanet& planet, const LidMomentumGeometry& geometry,
                       const LidMomentumForcing& forcing, Workers* workers, SphereRheologyWorkspace& ws) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const size_t nSize = size_t(n);
    auto& lidWs = *ws.lidWs;
    ws.lengthSquared.resize(nSize);
    ws.updated.resize(nSize);
    ws.aaLogX.resize(nSize);
    ws.aaPrevX.resize(nSize);
    ws.aaPrevF.resize(nSize);
    ws.aaActive.assign(nSize, 0);
    constexpr int MaxPicardPasses = 48;
    constexpr int AndersonM = SphereRheologyWorkspace::MaxAnderson;
    constexpr int GramEntries = SphereRheologyWorkspace::GramEntries;
    ws.aaX.resize(nSize);
    ws.aaF.resize(nSize);
    const int blocks = lidBlockCount(n);
    ws.gramBlocks.resize(size_t(blocks));
    ws.deltaSqBlocks.resize(size_t(blocks));
    Workers* workPool = n >= 2048 ? workers : nullptr;

    int aaCount = 0;
    std::array<int, AndersonM> aaOrder{};
    std::iota(aaOrder.begin(), aaOrder.end(), 0);
    double bestError = std::numeric_limits<double>::infinity();
    double prevError = std::numeric_limits<double>::infinity();
    int baseCgIters = 0, prevCgIters = 0;
    double rmsDeltaLogSinceMg = 0.0;
    bool stateMatchesBest = false;
    bool hasSavedBest = false;

    SphereProfile* prof = activeSphereProfile();
    for (int pass = 0; pass <= MaxPicardPasses; ++pass) {
        if (prof) prof->picardPasses.fetch_add(1, std::memory_order_relaxed);
        forCells(n, workers, [&](int begin, int end) {
            computeLidLengthSquaredBatch(begin, end, ws.cachedLid.data(), ws.rates.data(),
                                         ws.strengthMeta.data(), ws.strengthLayers.data(),
                                         ws.updated.data());
        });

        if (pass > 0) {
            const double error = lidMomentumForceErrorPrepared(grid, ws.updated, planet.velocity, workers,
                                                               geometry, forcing, lidWs, true);
            if (error <= 1.0) {
                ws.lengthSquared.swap(ws.updated);
                planet.tectonics.lastForceError = error;
                planet.tectonics.lastSolveConverged = true;
                stateMatchesBest = true;
                break;
            }
            // Defer saving 3x N-cell backup arrays until pass >= 20 so the >95% of steps
            // converging in < 20 passes never pay per-pass memcpy traffic. Gate bestError
            // tracking to pass >= 20 as well so an unsaved earlier minimum cannot prevent
            // saving a valid pass-20..47 fallback.
            const bool improved = (pass >= 20) && (error < bestError);
            if (improved) {
                bestError = error;
                if (pass < MaxPicardPasses) {
                    saveLidBestPicardState(lidWs, ws.rates, ws.bestRates, ws.updated, ws.bestLengths, workPool);
                    hasSavedBest = true;
                }
            }
            if (pass == MaxPicardPasses) {
                if (improved || !hasSavedBest) {
                    ws.lengthSquared.swap(ws.updated);
                    stateMatchesBest = true;
                    bestError = error;
                } else if (std::isfinite(bestError)) {
                    restoreLidBestTangentVelocity(lidWs);
                    ws.rates.swap(ws.bestRates);
                    ws.lengthSquared.swap(ws.bestLengths);
                    stateMatchesBest = false;
                }
                planet.tectonics.lastForceError = bestError;
                planet.tectonics.lastSolveConverged = std::isfinite(bestError) && bestError <= 1.0;
                break;
            }

            // Fused residual-difference update (dX, dF) + parallel block-reduced Anderson Gram matrix.
            // Interleaved float32 history (aaX/aaF) halves DRAM traffic while keeping Gram in double.
            bool usedAnderson = false;
            std::array<double, AndersonM> gamma{};
            const bool spike = error > 2.5 * prevError;
            if (pass >= 2) {
                int slot = 0;
                if (aaCount == AndersonM) {
                    slot = aaOrder[0];
                    for (int h = 0; h + 1 < AndersonM; ++h) aaOrder[size_t(h)] = aaOrder[size_t(h + 1)];
                    aaOrder[AndersonM - 1] = slot;
                } else {
                    slot = aaOrder[size_t(aaCount)];
                    ++aaCount;
                }
                forLidBlocks(n, workPool, [&](int block, int first, int last) {
                    std::array<double, GramEntries> acc{};
                    for (int i = first; i < last; ++i) {
                        const bool valid = ws.lengthSquared[size_t(i)] > 0.0 && ws.updated[size_t(i)] > 0.0;
                        const bool moved = valid && ws.updated[size_t(i)] != ws.lengthSquared[size_t(i)];
                        if (!ws.aaActive[size_t(i)]) {
                            if (!moved) continue;
                            ws.aaActive[size_t(i)] = 1;
                            ws.aaX[size_t(i)] = {};
                            ws.aaF[size_t(i)] = {};
                            ws.aaPrevX[size_t(i)] = ws.aaLogX[size_t(i)];
                            ws.aaPrevF[size_t(i)] = 0.0;
                        }
                        auto& xRow = ws.aaX[size_t(i)];
                        auto& fVec = ws.aaF[size_t(i)];
                        double fp = 0.0;
                        if (valid) {
                            const double xk = ws.aaLogX[size_t(i)];
                            fp = !moved ? 0.0 : (approx::log(ws.updated[size_t(i)]) - xk);
                            xRow[size_t(slot)] = float(xk - ws.aaPrevX[size_t(i)]);
                            fVec[size_t(slot)] = float(fp - ws.aaPrevF[size_t(i)]);
                            ws.aaPrevX[size_t(i)] = xk;
                            ws.aaPrevF[size_t(i)] = fp;
                        } else {
                            xRow[size_t(slot)] = fVec[size_t(slot)] = 0.0f;
                            ws.aaPrevX[size_t(i)] = ws.aaPrevF[size_t(i)] = 0.0;
                        }
                        if (!spike) {
                            double fRow[AndersonM];
                            for (int r = 0; r < aaCount; ++r) fRow[r] = double(fVec[size_t(aaOrder[size_t(r)])]);
                            int idx = 0;
                            for (int r = 0; r < aaCount; ++r) acc[size_t(idx++)] += fRow[r] * fp;
                            for (int r = 0; r < aaCount; ++r)
                                for (int c = r; c < aaCount; ++c) acc[size_t(idx++)] += fRow[r] * fRow[c];
                        }
                    }
                    ws.gramBlocks[size_t(block)] = acc;
                });

                if (!spike) {
                    std::array<double, GramEntries> total{};
                    for (int b = 0; b < blocks; ++b)
                        for (size_t k = 0; k < GramEntries; ++k) total[k] += ws.gramBlocks[size_t(b)][k];
                    std::array<std::array<double, AndersonM>, AndersonM> gram{};
                    std::array<double, AndersonM> rhs{};
                    int idx = 0;
                    for (int r = 0; r < aaCount; ++r) rhs[size_t(r)] = total[size_t(idx++)];
                    for (int r = 0; r < aaCount; ++r) {
                        for (int c = r; c < aaCount; ++c) {
                            gram[size_t(r)][size_t(c)] = total[size_t(idx)];
                            gram[size_t(c)][size_t(r)] = total[size_t(idx++)];
                        }
                    }
                    double trace = 0.0;
                    for (int r = 0; r < aaCount; ++r) trace += gram[size_t(r)][size_t(r)];
                    const double reg = 1.0e-10 * std::max(1.0, trace / double(aaCount));
                    for (int r = 0; r < aaCount; ++r) gram[size_t(r)][size_t(r)] += reg;
                    if (solveSmallLeastSquares(aaCount, gram, rhs, gamma)) {
                        double gammaNorm = 0.0;
                        for (int r = 0; r < aaCount; ++r) gammaNorm += std::abs(gamma[size_t(r)]);
                        if (std::isfinite(gammaNorm) && gammaNorm < 12.0) usedAnderson = true;
                    }
                }
            } else {
                forCells(n, workers, [&](int begin, int end) {
                    for (int i = begin; i < end; ++i) {
                        if (ws.lengthSquared[size_t(i)] > 0.0 && ws.updated[size_t(i)] > 0.0
                            && ws.updated[size_t(i)] != ws.lengthSquared[size_t(i)]) {
                            const double xk = ws.aaLogX[size_t(i)];
                            ws.aaActive[size_t(i)] = 1;
                            ws.aaX[size_t(i)] = {};
                            ws.aaF[size_t(i)] = {};
                            ws.aaPrevX[size_t(i)] = xk;
                            ws.aaPrevF[size_t(i)] = approx::log(ws.updated[size_t(i)]) - xk;
                        }
                    }
                });
            }

            const double beta = spike ? 0.35
                : (error > prevError ? 0.40 : (usedAnderson && error < 10.0 ? 1.0 : 0.75));
            ws.deltaSqBlocks.assign(size_t(blocks), 0.0);
            if (usedAnderson) {
                const double stepBound = error > prevError ? 1.0 : 2.0;
                forLidBlocks(n, workPool, [&](int block, int first, int last) {
                    double sumSq = 0.0;
                    for (int i = first; i < last; ++i) {
                        if (!ws.aaActive[size_t(i)]) continue;
                        if (ws.lengthSquared[size_t(i)] > 0.0 && ws.updated[size_t(i)] > 0.0) {
                            const double prevLog = ws.aaPrevX[size_t(i)];
                            double nextLog = prevLog + beta * ws.aaPrevF[size_t(i)];
                            const auto& xRow = ws.aaX[size_t(i)];
                            const auto& fVec = ws.aaF[size_t(i)];
                            for (int r = 0; r < aaCount; ++r) {
                                const int s = aaOrder[size_t(r)];
                                nextLog -= gamma[size_t(r)] * (double(xRow[size_t(s)]) + beta * double(fVec[size_t(s)]));
                            }
                            const double lo = std::min(prevLog, prevLog + ws.aaPrevF[size_t(i)]) - stepBound;
                            const double hi = std::max(prevLog, prevLog + ws.aaPrevF[size_t(i)]) + stepBound;
                            nextLog = std::clamp(nextLog, lo, hi);
                            ws.aaLogX[size_t(i)] = nextLog;
                            ws.updated[size_t(i)] = (nextLog == prevLog) ? ws.lengthSquared[size_t(i)] : approx::exp(nextLog);
                            const double d = nextLog - prevLog;
                            sumSq += d * d;
                        }
                    }
                    ws.deltaSqBlocks[size_t(block)] = sumSq;
                });
            } else {
                // Drop only the spiked newest vector (keeping prior healthy history intact).
                if (aaCount > 0) --aaCount;
                forLidBlocks(n, workPool, [&](int block, int first, int last) {
                    double sumSq = 0.0;
                    for (int i = first; i < last; ++i) {
                        if (!ws.aaActive[size_t(i)]) continue;
                        if (ws.lengthSquared[size_t(i)] > 0.0 && ws.updated[size_t(i)] > 0.0) {
                            const double prevLog = ws.aaPrevX[size_t(i)];
                            const double fVal = ws.aaPrevF[size_t(i)];
                            if (fVal == 0.0) {
                                ws.updated[size_t(i)] = ws.lengthSquared[size_t(i)];
                            } else {
                                const double nextLog = prevLog + beta * fVal;
                                ws.aaLogX[size_t(i)] = nextLog;
                                ws.updated[size_t(i)] = approx::exp(nextLog);
                                const double d = nextLog - prevLog;
                                sumSq += d * d;
                            }
                        }
                    }
                    ws.deltaSqBlocks[size_t(block)] = sumSq;
                });
            }
            double totalSq = 0.0;
            for (double sq : ws.deltaSqBlocks) totalSq += sq;
            rmsDeltaLogSinceMg += std::sqrt(totalSq / double(std::max(1, n)));
            prevError = error;
        } else {
            forCells(n, workers, [&](int begin, int end) {
                for (int i = begin; i < end; ++i)
                    ws.aaLogX[size_t(i)] = ws.updated[size_t(i)] > 0.0 ? approx::log(ws.updated[size_t(i)]) : 0.0;
            });
        }

        ws.lengthSquared.swap(ws.updated);
        // Eisenstat-Walker adaptive linear tolerance (including loose pass 0) & lazy SPD GMG reuse.
        // Pass 0 always rebuilds GMG deterministically so seekSpherePlanet is bit-identical to evolve.
        const double tolScale = (pass == 0) ? 12.0
            : (pass < MaxPicardPasses - 1 && prevError > 2.0) ? std::clamp(0.30 * prevError, 1.0, 16.0)
            : 1.0;
        const bool rebuildMg = (pass == 0) || (rmsDeltaLogSinceMg > 0.5)
                            || (baseCgIters > 0 && prevCgIters > std::max(10, baseCgIters * 2))
                            || (pass == MaxPicardPasses - 1);
        if (rebuildMg) rmsDeltaLogSinceMg = 0.0;
        int cgIters = 0;
        solveLidMomentumPrepared(grid, ws.lengthSquared, planet.velocity, workers, ws.rates,
                                 geometry, forcing, lidWs,
                                 {tolScale, rebuildMg, pass > 0, false, &cgIters, false});
        if (pass == 0) baseCgIters = std::max(4, cgIters);
        else if (tolScale <= 1.5 && baseCgIters <= 4) baseCgIters = std::max(4, cgIters);
        prevCgIters = cgIters;
    }

    recoverLidShearRates(grid, geometry, forcing, lidWs, ws.lengthSquared, ws.rates, stateMatchesBest, workers);
    projectLidVelocity(grid, geometry, lidWs, planet.velocity, workers);
    return stateMatchesBest;
}

void updateDamageAndRates(SpherePlanet& planet, double dtYears, Workers* workers, SphereRheologyWorkspace& ws) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasDamage = planet.tectonics.damage.size() == size_t(n);
    ws.plasticFrac.assign(size_t(n), 0.0);
    if (hasDamage) {
        ws.damageScratch.assign(size_t(n), 0.0f);
        ws.damageActive.assign(size_t(n), 0);
    }
    // Symmetric nonlocal strain regularization scaled to local lithospheric thickness H
    // (Bažant & Jirásek 2002; Bercovici & Ricard 2014, credits/planet.md): uses true Laplacian
    // smoothing weight (H / h)² capped for explicit stability, without hardcoded length scales.
    const double hSpacing = std::max(1.0, grid.meanSpacing);
    const double invH2 = 1.0 / (hSpacing * hSpacing);
    constexpr double ActiveStrainRateFloor = 1.0e-16 * JulianYear;
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[size_t(i)];
            if (thickness <= 0.0) continue;
            const auto& r = ws.rates[size_t(i)];
            planet.strainRate[size_t(i)] = float(r.strain);
            planet.shearRate[size_t(i)] = float(r.shear);
            planet.divergence[size_t(i)] = float(r.divergence);
            planet.viscosity[size_t(i)] = float(ws.lengthSquared[size_t(i)] * BasalDrag / (thickness * LithosphereViscosity));
            double nbrStrainSum = 0.0;
            int nbrSolid = 0;
            const uint8_t deg = grid.degree[size_t(i)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[size_t(i)][k];
                if (ws.cachedLid[size_t(nb)] <= 0.0) continue;
                nbrStrainSum += ws.rates[size_t(nb)].strain;
                ++nbrSolid;
            }
            const double nonlocalNbrWeight = std::clamp(0.15 * (thickness * thickness) * invH2, 0.0, 0.12);
            const double nbrMeanStrain = nbrSolid > 0 ? (nbrStrainSum / double(nbrSolid)) : r.strain;
            const double effStrain = flerp(r.strain, nbrMeanStrain, nonlocalNbrWeight);
            const double extShare = extensionShareFor(r);
            const double old = hasDamage ? std::clamp(double(planet.tectonics.damage[size_t(i)]), 0.0, 1.0) : 0.0;
            const auto evo = lidDamageEvolution(ws.strengthMeta[size_t(i)], ws.strengthLayers[size_t(i)],
                                                effStrain / JulianYear, extShare,
                                                ws.surfaceKelvin[size_t(i)], ws.localMantleK[size_t(i)],
                                                old, dtYears, double(planet.magmaShare[size_t(i)]));
            ws.plasticFrac[size_t(i)] = r.strain > 0.0 ? std::clamp(evo.plasticStrainPerSecond * JulianYear / r.strain, 0.0, 1.0) : 0.0;
            if (hasDamage) {
                ws.damageScratch[size_t(i)] = float(evo.nextDamage);
                ws.damageActive[size_t(i)] = (effStrain >= ActiveStrainRateFloor) ? 1 : 0;
            }
        }
    });
    ws.anyContinentalRiftCandidate = false;
    {
        const int blocks = lidBlockCount(n);
        ws.deltaSqBlocks.assign(size_t(blocks), 0.0);
        forLidBlocks(n, n >= 2048 ? workers : nullptr, [&](int block, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (planet.felsic[size_t(i)] >= 8'000.0 * grid.area[size_t(i)]) {
                    ws.deltaSqBlocks[size_t(block)] = 1.0;
                    break;
                }
            }
        });
        for (double flag : ws.deltaSqBlocks) {
            if (flag > 0.0) { ws.anyContinentalRiftCandidate = true; break; }
        }
    }
    if (hasDamage && dtYears > 0.0) {
        // Nonlocal damage diffusion scaled to local lithospheric thickness H over its own
        // Bercovici & Ricard (2014) healing rate (CFL-capped at 0.15 per step).
        forCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = ws.cachedLid[size_t(i)];
                if (thickness <= 0.0) continue;
                double d = double(ws.damageScratch[size_t(i)]);
                if (ws.damageActive[size_t(i)]) {
                    const double recRate = lidDamageRecoveryPerYear(ws.surfaceKelvin[size_t(i)], ws.localMantleK[size_t(i)]);
                    const double regWeight = std::clamp((thickness * thickness) * invH2 * recRate * dtYears, 0.0, 0.15);
                    if (regWeight > 0.0) {
                        double nbrSum = 0.0;
                        int nbrCount = 0;
                        const uint8_t deg = grid.degree[size_t(i)];
                        for (uint8_t k = 0; k < deg; ++k) {
                            const int nb = grid.neighbors[size_t(i)][k];
                            if (ws.cachedLid[size_t(nb)] <= 0.0 || !ws.damageActive[size_t(nb)]) continue;
                            nbrSum += double(ws.damageScratch[size_t(nb)]);
                            ++nbrCount;
                        }
                        if (nbrCount >= 2) d = flerp(d, nbrSum / double(nbrCount), regWeight);
                    }
                }
                planet.tectonics.damage[size_t(i)] = float(std::clamp(d, 0.0, 1.0));
            }
        });
    }
}

void projectEdgeFluxAndContact(const SpherePlanet& planet, const LidMomentumGeometry& geometry,
                               Workers* workers, SphereRheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState) {
    const IcoGrid& grid = *planet.grid;
    const int edgeCount = int(grid.edges.size());
    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const IcoEdge& edge = grid.edges[size_t(e)];
            if (ws.cachedLid[size_t(edge.left)] <= 0.0 || ws.cachedLid[size_t(edge.right)] <= 0.0) {
                flow.flux[size_t(e)] = 0.0;
                continue;
            }
            const Vec3 mid = normalized(grid.centre[size_t(edge.left)] + grid.centre[size_t(edge.right)]);
            const Vec3 left = parallelTransport(planet.velocity[size_t(edge.left)], grid.centre[size_t(edge.left)], mid);
            const Vec3 right = parallelTransport(planet.velocity[size_t(edge.right)], grid.centre[size_t(edge.right)], mid);
            flow.flux[size_t(e)] = 0.5 * dot(left + right, edge.normal) * edge.length;
        }
    };
    if (workers && edgeCount >= 12288) workers->parallelFor(edgeCount, projectFlux, 4096);
    else projectFlux(0, edgeCount);

    flow.compression.resize(size_t(edgeCount));
    flow.localizedClosing.resize(size_t(edgeCount));
    if (ws.anyContinentalRiftCandidate) flow.localizedOpening.resize(size_t(edgeCount));
    else flow.localizedOpening.clear();
    // Evaluate rock-on-rock normal contact compression using the intact (damage = 0)
    // lithospheric viscosity profile at the solved strain rate (Gurnis et al. 2004;
    // Gao & Wang 2014): scalar shear damage weakens fault slip in the momentum solve
    // without eliminating intact rock-on-rock compressive push across closed faults,
    // and in plastic yielding η_intact(ε̇)·ε̇ automatically equals intact yield strength
    // independent of mesh spacing or second-ring reach.
    const int nCells = grid.cells;
    ws.updated.resize(size_t(nCells));
    const bool hasDamage = planet.tectonics.damage.size() == size_t(nCells);
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == size_t(nCells);
    const bool hasElevation = !planet.elevation.empty();
    const bool hasAltered = !planet.alteredCrust.empty();
    const bool planetHasOcean = planet.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (BulkMantleRefViscosity * refMantleViscRatio);
    constexpr double SaturatedHydratedWaterM = CrustHydrationDepthM * BasaltDensity
        * HydratedBasaltWaterFraction / LiquidEquivalentDensity;
    constexpr double InvJulianYear = 1.0 / JulianYear;
    constexpr double InvBasalDrag = 1.0 / BasalDrag;
    forCells(nCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[size_t(i)];
            if (thickness <= 0.0) {
                ws.updated[size_t(i)] = 0.0;
                continue;
            }
            const bool weakened = (hasDamage && planet.tectonics.damage[size_t(i)] > 1.0e-4f)
                || (hasFaultSlip && planet.tectonics.faultPlasticSlipM[size_t(i)] > 1.0f);
            if (!weakened) {
                ws.updated[size_t(i)] = ws.lengthSquared[size_t(i)];
                continue;
            }
            const double craton = cratonShareAt(planet, size_t(i));
            double coastalWet = 0.0;
            if (planetHasOcean && hasElevation) {
                const double localMarine = marineLevelAt(planet, size_t(i));
                if (localMarine != DryWaterLevel) {
                    const double subDepth = std::max(0.0, localMarine - double(planet.elevation[size_t(i)]));
                    coastalWet = std::clamp((subDepth + 400.0) / 800.0, 0.5, 1.0);
                } else if (planet.seaLevel > DryWaterLevel * 0.5) {
                    const double aboveSea = double(planet.elevation[size_t(i)]) - planet.seaLevel;
                    if (aboveSea >= 0.0) coastalWet = std::clamp((400.0 - aboveSea) / 800.0, 0.0, 0.5);
                }
            }
            const double hydratedM = hasAltered
                ? (planet.alteredCrust[size_t(i)].shallowWater + planet.alteredCrust[size_t(i)].buriedWater) / grid.area[size_t(i)]
                : 0.0;
            const double alteredHydration = planetHasOcean
                ? std::clamp(hydratedM / SaturatedHydratedWaterM, 0.25 * (1.0 - craton), 1.0) : 0.0;
            const double localFriction = flerp(0.55, 0.25, std::max(coastalWet, alteredHydration));
            const double felsicM = planet.felsic[size_t(i)] / grid.area[size_t(i)];
            const auto intact = prepareLidStrengthProfile(
                ws.surfaceKelvin[size_t(i)], thickness, localFriction,
                craton, 0.0, ws.localMantleK[size_t(i)], felsicM, minLidMaxVisc, 1.0, 0.0);
            const auto& r = ws.rates[size_t(i)];
            const double extShare = extensionShareFor(r);
            const double intactVisc = lidViscosityForStrain(intact.meta, intact.layers,
                                                            r.strain * InvJulianYear, extShare);
            ws.updated[size_t(i)] = std::max(ws.lengthSquared[size_t(i)], thickness * intactVisc * InvBasalDrag);
        }
    });
    lidContactCompression(grid, ws.updated, planet.velocity, flow.compression, geometry, workers,
                          ws.plasticFrac, flow.localizedClosing, ws.lidWs.get(), reuseCachedState,
                          flow.localizedOpening);
}

} // namespace

void solveSphereRheology(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers,
                         LidFlow& flow, SphereRheologyWorkspace* externalWs) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    SphereRheologyWorkspacePtr localWs;
    SphereRheologyWorkspace* wsPtr = externalWs;
    if (!wsPtr) {
        localWs = makeSphereRheologyWorkspace();
        wsPtr = localWs.get();
    } else if (!wsPtr->lidWs) {
        wsPtr->lidWs = makeLidMomentumWorkspace();
    }
    auto& ws = *wsPtr;

    prepareColumnsAndProfiles(planet, dtYears, lidHeat, workers, flow, ws);
    computeSlabPull(planet, flow, workers, ws);

    flow.flux.assign(grid.edges.size(), 0.0);
    double lidIntegral = 0.0, area = 0.0;
    for (int i = 0; i < n; ++i) {
        lidIntegral += ws.cachedLid[size_t(i)] * grid.area[size_t(i)];
        area += grid.area[size_t(i)];
    }
    planet.state.lithosphereM = lidIntegral / area;
    planet.tectonics.lastForceError = 0.0;
    planet.tectonics.lastSolveConverged = true;
    if (lidIntegral <= 0.0) {
        flow.compression.clear();
        flow.localizedClosing.clear();
        flow.localizedOpening.clear();
        return;
    }

    auto& geometry = planet.tectonics.lidGeometry;
    if (!geometry) geometry = prepareLidMomentumGeometry(grid, workers);
    const auto& forcing = prepareLidMomentumForcing(grid, ws.cachedLid, ws.basalTarget, ws.columnStress,
                                                    ws.slabPull, *geometry, ws.basalDragScale, workers,
                                                    *ws.lidWs, ws.passiveDragScale, ws.triCompliance);
    const bool reuseCachedState = runAndersonPicard(planet, *geometry, forcing, workers, ws);
    updateDamageAndRates(planet, dtYears, workers, ws);
    projectEdgeFluxAndContact(planet, *geometry, workers, ws, flow, reuseCachedState);
}

LidFlow solveSphereRheology(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers) {
    LidFlow flow;
    solveSphereRheology(planet, dtYears, lidHeat, workers, flow, nullptr);
    return flow;
}

} // namespace derivean::sim
