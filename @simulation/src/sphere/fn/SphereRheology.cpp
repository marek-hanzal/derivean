// Cohesive viscoplastic sheet rheology (1044 lines): column prep, slab pull & overriding trench suction,
// Eisenstat-Walker Anderson-accelerated Picard with lazy GMG reuse, Bercovici-Ricard damage and face-flux projection.
#include "sphere/fn/SphereRheology.hpp"

#include "sphere/fn/SphereSlabPath.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"
#include "rheology/fn/LidMomentum.hpp"
#include "rheology/fn/LidStrength.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/fn/Marine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "sphere/fn/SphereSubduction.hpp"
#include "planet/type/Planet.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include "isostasy/fn/ElasticThickness.hpp"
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
    rheology::LidMomentumWorkspacePtr lidWs;
    std::vector<double> surfaceKelvin;
    std::vector<double> localMantleK;
    std::vector<rheology::LidStrain> rates;
    std::vector<geometry::Vec3> basalTarget;
    std::vector<rheology::LidColumnStress> columnStress;
    std::vector<geometry::Vec3> slabPull;
    std::vector<double> basalDragScale;
    std::vector<double> passiveDragScale;
    std::vector<double> triCompliance;
    std::vector<double> donorStressGuide;
    std::vector<double> cachedLid;
    std::vector<rheology::LidStrengthMeta> strengthMeta;
    std::vector<rheology::LidStrengthLayers> strengthLayers;
    std::vector<uint32_t> pathStart;
    std::vector<uint8_t> hasOutgoingSlab;
    std::vector<double> lengthSquared, updated;
    std::vector<rheology::LidStrain> bestRates;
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
    ws->lidWs = rheology::makeLidMomentumWorkspace();
    return ws;
}

namespace {

inline double flerp(double a, double b, double t) { return std::fma(t, b - a, a); }

rheology::LidColumnStress columnStressFromLoad(const planet::Planet& planet, int cell, const SphereColumnLoad& load,
                                     double dtYears) {
    const double potential = load.potential * astronomy::JulianYear / petrology::BasalDrag;
    // Linearized crustal thickening restoring stiffness dG/dln(h_c) (England & McKenzie 1982;
    // Ghosh et al. 2009; Hughes 2000 §4.2, credits/planet.md): gravitational/isostatic mass
    // conservation does not relax on the elastic Maxwell timescale tau_M = eta / G, so exact
    // Crank-Nicolson midpoint linearization integrates over 0.5 * dtYears (giving 0.5 * dt * 2G = dt * G,
    // guaranteeing |div(u)| * dt <= 1 without P1 volumetric over-stiffening on long steps).
    const double mobile = 1.0 - planet.crust.magmaShare[size_t(cell)];
    const double restoring = load.restoringPotential * astronomy::JulianYear / petrology::BasalDrag;
    const double horizonYears = std::max(0.0, dtYears);
    return {potential, horizonYears * mobile * std::max(0.0, restoring)};
}

// Exact Byerlee (1978) + Brace & Kohlstedt (1980) hydrostatic pore-pressure effective friction:
// mu_eff = ByerleeHighFriction * (1 - lambda_hyd * rho_w / rho_m), where lambda_hyd in [0, 1]
// is actual submarine or hydrothermally altered-crust saturation.
double effectiveColumnFriction(const planet::Planet& planet, size_t cell,
                               bool planetHasOcean, bool hasElevation, bool hasAltered) {
    constexpr double SaturatedHydratedWaterM = petrology::CrustHydrationDepthM * petrology::BasaltDensity
        * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity;
    constexpr double HydrostaticPoreRatio = physics::SeawaterDensity / mantle::MantleDensity;
    const double marineSat = (planetHasOcean && hasElevation && ocean::marineLevelAt(planet, cell) != ocean::DryWaterLevel)
        ? 1.0 : 0.0;
    const double hydratedM = hasAltered
        ? (planet.crust.alteredCrust[cell].shallowWater + planet.crust.alteredCrust[cell].buriedWater) / planet.grid->area[cell]
        : 0.0;
    const double alteredSat = std::clamp(hydratedM / SaturatedHydratedWaterM, 0.0, 1.0);
    const double saturation = std::max(marineSat, alteredSat);
    return petrology::ByerleeHighFriction * (1.0 - saturation * HydrostaticPoreRatio);
}

geometry::Vec3 parallelTransport(geometry::Vec3 v, geometry::Vec3 from, geometry::Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

// Evaluates instantaneous dynamic slab dip and rollback kinematics for donor -> overriding
// across `edge` from serialized planet state (Lallemand, Heuret & Boutelier 2005; Heuret &
// Lallemand 2005; Schellart et al. 2007, 2008; Funiciello et al. 2008). Overriding-plate
// absolute motion v_up is sampled on the landward interior behind the forearc margin cell
// so trench-suction motion of the margin sliver itself does not cancel rollback.
SlabDynamics slabDynamicsForContact(const planet::Planet& planet, const LidFlow& flow,
                                    const SphereRheologyWorkspace& ws,
                                    int donor, int overriding, const grid::IcoEdge& edge) {
    const double donorLid = lithosphereDepthAt(planet, size_t(donor));
    if (!(donorLid > 0.0)) return {};
    const grid::IcoGrid& grid = *planet.grid;
    const double intactTe = isostasy::effectiveElasticThicknessM(planet, size_t(donor), false);
    const double excessKgM2 = flow.columnLoads[size_t(donor)].sinking.excessKgM2;
    const geometry::Vec3 towardOver = edge.normal * (edge.left == donor ? 1.0 : -1.0);
    const geometry::Vec3 trenchMid = normalized(grid.centre[size_t(edge.left)] + grid.centre[size_t(edge.right)]);
    const bool hasVel = planet.lid.velocity.size() == size_t(grid.cells);
    double overTrenchwardSum = 0.0;
    int overInteriorCount = 0;
    if (hasVel) {
        const geometry::Vec3 overPos = grid.centre[size_t(overriding)];
        const uint8_t deg = grid.degree[size_t(overriding)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int nb = grid.neighbors[size_t(overriding)][k];
            if (nb == donor || lithosphereDepthAt(planet, size_t(nb)) <= 0.0) continue;
            if (dot(grid.centre[size_t(nb)] - overPos, towardOver) <= 0.0) continue;
            const geometry::Vec3 rel = parallelTransport(planet.lid.velocity[size_t(nb)] - ws.basalTarget[size_t(nb)],
                                               grid.centre[size_t(nb)], trenchMid);
            overTrenchwardSum += dot(rel, towardOver * -1.0);
            ++overInteriorCount;
        }
        if (overInteriorCount == 0 && lithosphereDepthAt(planet, size_t(overriding)) > 0.0) {
            const geometry::Vec3 rel = parallelTransport(planet.lid.velocity[size_t(overriding)] - ws.basalTarget[size_t(overriding)],
                                               overPos, trenchMid);
            overTrenchwardSum = dot(rel, towardOver * -1.0);
            overInteriorCount = 1;
        }
    }
    const double overTrenchwardMPerYr = overInteriorCount > 0 ? (overTrenchwardSum / double(overInteriorCount)) : 0.0;
    double convMPerYr = 0.0;
    if (hasVel) {
        const geometry::Vec3 vDonor = parallelTransport(planet.lid.velocity[size_t(donor)], grid.centre[size_t(donor)], trenchMid);
        const geometry::Vec3 vOver = parallelTransport(planet.lid.velocity[size_t(overriding)], grid.centre[size_t(overriding)], trenchMid);
        convMPerYr = std::max(0.0, dot(vDonor - vOver, towardOver));
    }
    const double viscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(ws.localMantleK[size_t(donor)]));
    return computeSlabDynamics({donorLid, intactTe, excessKgM2, overTrenchwardMPerYr, convMPerYr, viscRatio});
}

double extensionShareFor(const rheology::LidStrain& r) {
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
void forCells(int n, core::Workers* workers, const Work& fn) {
    if (workers && n >= 2048) workers->parallelFor(n, fn, 512);
    else fn(0, n);
}

void prepareColumnsAndProfiles(planet::Planet& planet, double dtYears, LidHeat lidHeat,
                               core::Workers* workers, LidFlow& flow, SphereRheologyWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const size_t nSize = size_t(n);
    ws.surfaceKelvin.resize(nSize);
    ws.localMantleK.resize(nSize);
    ws.rates.assign(nSize, rheology::LidStrain{});
    ws.basalTarget.resize(nSize);
    ws.columnStress.resize(nSize);
    const bool hasUnderthrust = !planet.tectonics.underthrust.empty();
    const bool hasDeepPull = !planet.tectonics.slabPullMass.empty();
    const bool hasPull = hasDeepPull || hasUnderthrust;
    if (hasPull) {
        ws.slabPull.assign(nSize, geometry::Vec3{});
        flow.openedCells.assign(nSize, 0);
    } else {
        ws.slabPull.clear();
        flow.openedCells.clear();
    }
    flow.columnLoads.resize(nSize);
    ws.cachedLid.resize(nSize);

    const double seconds = dtYears * astronomy::JulianYear;
    double lidEnergy = 0.0;
    if (lidHeat.meanEnergy != 0.0 && lidHeat.boundaryM > 0.0) {
        double conductance = 0.0, area = 0.0;
        for (int i = 0; i < n; ++i) {
            conductance += grid.area[size_t(i)] / std::max(lidHeat.boundaryM, lithosphereDepthAt(planet, size_t(i)));
            area += grid.area[size_t(i)];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
    }

    const mantle::MantleSampleCache mantleCache = mantle::prepareMantleSampleCache(planet.mantle);
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const mantle::MantleSample mantle = mantle::sampleMantleAt(planet.mantle, grid.centre[size_t(i)],
                                                                       (*planet.mantleCellSamples)[size_t(i)], mantleCache);
            const double localSurface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mantle.temp;
            const double ambientK = planet.state.mantlePotentialKelvin + mantle.temp;
            ws.surfaceKelvin[size_t(i)] = localSurface;
            ws.localMantleK[size_t(i)] = ambientK;
            const double melt = petrology::primordialMeltFraction(localSurface);
            const double priorThickness = lithosphereDepthAt(planet, size_t(i));
            const double energy = lidEnergy != 0.0 ? lidEnergy / std::max(lidHeat.boundaryM, priorThickness) : 0.0;
            stepSphereLid(planet, size_t(i), localSurface, energy, seconds, ambientK, mantle.temp);
            planet.mantleTemp[size_t(i)] = float(mantle.temp);
            planet.crust.magmaShare[size_t(i)] = float(melt);
            if (melt > 0.35) planet.crust.meltTime[size_t(i)] = float(planet.time);

            const double thickness = lithosphereDepthAt(planet, size_t(i));
            ws.cachedLid[size_t(i)] = thickness;
            ws.basalTarget[size_t(i)] = mantle.velocity;
            if (!ws.slabPull.empty() && (priorThickness <= 0.0 || thickness <= 0.0)) {
                if (hasDeepPull) planet.tectonics.slabPullMass[size_t(i)] = {};
                flow.openedCells[size_t(i)] = 1;
            }
            if (thickness <= 0.0) {
                planet.lid.velocity[size_t(i)] = {};
                planet.lid.divergence[size_t(i)] = planet.lid.shearRate[size_t(i)] = planet.lid.strainRate[size_t(i)] = 0.0f;
                planet.lid.viscosity[size_t(i)] = 0.0f;
                ws.columnStress[size_t(i)] = {};
                flow.columnLoads[size_t(i)] = {};
            } else {
                const auto load = sphereColumnLoadAt(planet, size_t(i));
                flow.columnLoads[size_t(i)] = load;
                ws.rates[size_t(i)].strain = priorThickness > 0.0 ? double(planet.lid.strainRate[size_t(i)]) : 1.0e-15 * astronomy::JulianYear;
                ws.rates[size_t(i)].divergence = priorThickness > 0.0 ? double(planet.lid.divergence[size_t(i)]) : 0.0;
            }
        }
    });

    ws.basalDragScale.resize(nSize);
    ws.passiveDragScale.assign(nSize, 0.0);
    ws.triCompliance.assign(grid.triangles.size(), 1.0);
    ws.donorStressGuide.assign(nSize, 0.0);
    ws.strengthMeta.resize(nSize);
    ws.strengthLayers.resize(nSize);

    // Match SphereSubduction's disconnection predicate 1:1 BEFORE megathrust compliance and
    // slab-pull force assembly so an open/refrozen donor OR overriding host never exerts
    // ghost slab pull, trench suction, or megathrust weakening across a detached edge.
    const auto contactDisconnected = [&](int a, int b) {
        return ws.cachedLid[size_t(a)] <= 0.0 || ws.cachedLid[size_t(b)] <= 0.0
            || (!flow.openedCells.empty() && (flow.openedCells[size_t(a)] || flow.openedCells[size_t(b)]));
    };
    if (hasDeepPull) {
        forCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                auto& pullRow = planet.tectonics.slabPullMass[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (pullRow[k] != 0.0 && contactDisconnected(i, grid.neighbors[size_t(i)][k]))
                        pullRow[k] = 0.0;
                }
            }
        });
    }

    // Smooth inter-plate megathrust interface compliance computed directly from Gao & Wang (2014)
    // megathrust shear stress (~15 MPa at 5e-15 s^-1 -> MegathrustViscosityPaS = 1.5e21 Pa s)
    // over MaximumLithosphereViscosity (Flesch et al. 2000; Rudi et al. 2020). Ramps smoothly
    // from MinFaultFriction to 1.0 of the donor plate's physical trench-hinge resistance (Lallemand
    // et al. 2008; Conrad & Hager 1999) so slab pull drives the trailing oceanic stress guide rather
    // than tearing a 1-cell back-trench dipole (Conrad & Lithgow-Bertelloni 2002; Schellart 2004).
    constexpr double MegathrustCompliance = rheology::MegathrustViscosityPaS / rheology::MaximumLithosphereViscosity;
    const double logMegathrustCompliance = core::exact::log(MegathrustCompliance);
    const auto applyMegathrust = [&](int donor, const grid::IcoEdge& edge, double pullKg) {
        if (donor < 0 || !(edge.length > 0.0) || !(pullKg > 0.0)) return;
        const int overriding = edge.left == donor ? edge.right : edge.left;
        if (contactDisconnected(donor, overriding)) return;
        const double donorLid = ws.cachedLid[size_t(donor)];
        const SlabDynamics dyn = slabDynamicsForContact(planet, flow, ws, donor, overriding, edge);
        const double hingeForceNPerM = slabHingeResistanceNPerM(
            isostasy::effectiveElasticThicknessM(planet, size_t(donor), false), donorLid, dyn.dipRad);
        if (!(hingeForceNPerM > 0.0)) return;
        const double pullForceNPerM = (pullKg / edge.length) * physics::Gravity * slabDescent(dyn.dipRad);
        const double onsetForceNPerM = petrology::MinFaultFriction * hingeForceNPerM;
        if (pullForceNPerM <= onsetForceNPerM) return;
        const double ramp = std::clamp((pullForceNPerM - onsetForceNPerM) / ((1.0 - petrology::MinFaultFriction) * hingeForceNPerM), 0.0, 1.0);
        // Geometric (log-viscosity) composite compliance c = (eta_mega / eta_plate)^ramp transitions
        // smoothly without a low-pull cliff, while synchronizing donorStressGuide = 1 - c so slab pull
        // drives the trailing oceanic plate rather than tearing a 1-cell back-trench dipole
        // (Zhong & Gurnis 1996; Gao & Wang 2014; Ruff & Kanamori 1980).
        const double c = core::exact::exp(ramp * logMegathrustCompliance);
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

    const bool planetHasOcean = planet.ocean.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    // Poiseuille-Couette asthenospheric channel traction (Hoink & Lenardic 2010 §4.1 Eqs. 11-12;
    // Conrad & Lithgow-Bertelloni 2006; Paulson & Richards 2009; Mitrovica & Forte 2004;
    // Dziewonski & Anderson 1981 PREM; Stein & Stein 1992 GDH1; Hirth & Kohlstedt 2003 Table 1;
    // Turcotte & Schubert 2014 §6.21; Moresi & Solomatov 1998):
    // 1. Horizontal continuity of convective flux Q = h_a * u_m through the low-viscosity channel
    //    between plate (u_p) and stiffer upper mantle (u_m) adds Poiseuille return-flow shear
    //    3 * (eta_a / h_a) * (u_m - u_p) to Couette shear (eta_a / h_a) * (u_m - u_p) -> 4x factor.
    // 2. Asthenospheric wet-olivine dislocation creep (n = 3.5, E* = 480 kJ/mol) sets the effective
    //    temperature sensitivity exp((E*/(n*R)) * (1/T - 1/T_ref)), bounded by AsthUpperMantleRatio.
    // 3. High-Rayleigh convective shear-layer thinning (blDepthRatio = cbrt(viscRatio / deltaTRatio)
    //    <= 1, matching MantleVelocity.cpp) contracts the shear channel in hot Archean mantles
    //    while cratonic keels compress the geometric 410 km channel down to 110 km (2.86x keel drag).
    constexpr double PoiseuilleCouetteFactor = 4.0;
    constexpr double WetOlivineEffActK = 480'000.0 / (3.5 * physics::MolarGasConstant);
    constexpr double ReferenceDeltaT = mantle::ReferenceMantleKelvin - 288.0;
    constexpr double RefOceanPlateM = 95'000.0; // Stein & Stein (1992) GDH1 equilibrium oceanic plate
    constexpr double RefOceanChannelM = mantle::AsthenosphereBaseM - RefOceanPlateM;
    constexpr double MinAsthChannelM = mantle::AsthenosphereBaseM - petrology::MaxLithosphereDepthM;
    constexpr double AsthUpperMantleRatio = mantle::UpperMantleRefViscosity / petrology::AsthenosphereViscosity;
    const double deltaTRatio = std::max(0.05, std::max(0.0, planet.state.mantlePotentialKelvin - planet.climate.surfaceKelvin) / ReferenceDeltaT);
    const double blDepthRatio = std::min(1.0, core::exact::cbrt(refMantleViscRatio / deltaTRatio));
    const double refAsthViscRatio = core::exact::exp(WetOlivineEffActK * (1.0 / std::max(500.0, planet.state.mantlePotentialKelvin) - 1.0 / mantle::ReferenceMantleKelvin));
    const double minLocalViscRatio = refAsthViscRatio / AsthUpperMantleRatio;
    const double maxLocalViscRatio = refAsthViscRatio * AsthUpperMantleRatio;
    const bool hasDamage = planet.tectonics.damage.size() == nSize;
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == nSize;
    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool hasElevation = !planet.topography.elevation.empty();
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double craton = cratonShareAt(planet, size_t(i));
            const double ambientK = ws.localMantleK[size_t(i)];
            const double thickness = ws.cachedLid[size_t(i)];
            const double rawAsthRatio = core::approx::exp(WetOlivineEffActK * (1.0 / std::max(500.0, ambientK) - 1.0 / mantle::ReferenceMantleKelvin));
            const double localViscRatio = std::clamp(rawAsthRatio, minLocalViscRatio, maxLocalViscRatio);
            const double geomChannelM = std::max(MinAsthChannelM, mantle::AsthenosphereBaseM - thickness);
            const double shearChannelM = std::max(MinAsthChannelM, geomChannelM * blDepthRatio);
            ws.basalDragScale[size_t(i)] = PoiseuilleCouetteFactor * localViscRatio * (RefOceanChannelM / shearChannelM);
            if (thickness > 0.0) {
                const double cellDamage = hasDamage ? std::clamp(double(planet.tectonics.damage[size_t(i)]), 0.0, 1.0) : 0.0;
                const double localFriction = effectiveColumnFriction(planet, size_t(i), planetHasOcean, hasElevation, hasAltered);
                const double felsicM = planet.crust.felsic[size_t(i)] / grid.area[size_t(i)];
                const double guideScale = 1.0 - ws.donorStressGuide[size_t(i)];
                const double effDamage = cellDamage * guideScale;
                const double faultFloor = std::min(1.0, petrology::MinFaultFriction / std::max(petrology::MinFaultFriction, localFriction));
                const double rawInherited = hasFaultSlip
                    ? std::max(faultFloor, inheritedFaultStrengthShare(double(planet.tectonics.faultPlasticSlipM[size_t(i)])))
                    : 1.0;
                const double inheritedFault = flerp(1.0, rawInherited, guideScale);
                const double localAnomalyK = std::max(0.0, ws.localMantleK[size_t(i)] - planet.state.mantlePotentialKelvin);
                rheology::prepareLidStrengthProfileInto(
                    ws.surfaceKelvin[size_t(i)], thickness, localFriction,
                    ws.strengthMeta[size_t(i)], ws.strengthLayers[size_t(i)],
                    craton, effDamage, ambientK, felsicM, minLidMaxVisc, inheritedFault, localAnomalyK);
                ws.columnStress[size_t(i)] = columnStressFromLoad(planet, i, flow.columnLoads[size_t(i)], dtYears);
            } else {
                ws.strengthMeta[size_t(i)] = {};
            }
        }
    });
}

void computeSlabPull(const planet::Planet& planet, const LidFlow& flow, core::Workers* workers, SphereRheologyWorkspace& ws) {
    if (ws.slabPull.empty()) return;
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const auto& paths = planet.tectonics.underthrust;
    const auto& mass = planet.tectonics.slabPullMass;
    ws.pathStart.assign(size_t(n) + 1, 0);
    for (const auto& p : paths) ++ws.pathStart[size_t(p.donor) + 1];
    for (int i = 0; i < n; ++i) ws.pathStart[size_t(i + 1)] += ws.pathStart[size_t(i)];
    ws.hasOutgoingSlab.assign(size_t(n), 0);
    // Stokes boundary-layer terminal slab sinking velocity scaling v_term = v_ref / eta_ratio^(2/3)
    // (Goes et al. 2008 Fig. 2, v_ref = 15 cm/yr at modern Tp; Foley & Bercovici 2014 §3.1).
    constexpr double ReferenceTerminalSlabSpeedMYr = 0.15;
    const double bulkViscRatio = std::max(1.0e-12, mantle::mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double invBulkViscTwoThirds = 1.0 / core::approx::cbrt(bulkViscRatio * bulkViscRatio);
    const double terminalSlabSpeed = ReferenceTerminalSlabSpeedMYr * invBulkViscTwoThirds;
    const double refRollbackFloorSpeed = mantle::ReferenceMantleSpeedMPerYear * invBulkViscTwoThirds;
    // Net horizontal slab-pull ceiling (MaxNetSlabPullNPerM = 5.3 TN/m from SphereSlabPath.hpp;
    // Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Schellart 2004; Turcotte & Schubert 2014).
    constexpr double forcePerMass = SlabStressGuideEfficiency * physics::Gravity;
    const bool hasMass = !mass.empty();

    const auto contactDisconnected = [&](int a, int b) {
        return ws.cachedLid[size_t(a)] <= 0.0 || ws.cachedLid[size_t(b)] <= 0.0
            || (!flow.openedCells.empty() && (flow.openedCells[size_t(a)] || flow.openedCells[size_t(b)]));
    };

    // Pass 1: downgoing donor slab pull and passive sinking resistance (per-cell write only).
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const uint32_t pBegin = ws.pathStart[size_t(i)], pEnd = ws.pathStart[size_t(i + 1)];
            if ((!hasMass && pBegin == pEnd) || ws.cachedLid[size_t(i)] <= 0.0
                || (!flow.openedCells.empty() && flow.openedCells[size_t(i)])) continue;
            const double localPullCapNPerM = MaxNetSlabPullNPerM;
            std::array<double, 6> attached{};
            bool anyAttached = false;
            if (hasMass) {
                for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                    const double m = mass[size_t(i)][k];
                    if (m != 0.0 && !contactDisconnected(i, grid.neighbors[size_t(i)][k])) {
                        attached[k] = m;
                        anyAttached |= m != 0.0;
                    }
                }
            }
            for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                const auto& c = paths[pi];
                const auto& edge = grid.edges[size_t(c.edge)];
                const int other = edge.left == i ? edge.right : edge.left;
                if (contactDisconnected(i, other)) continue;
                for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                    if (grid.neighbors[size_t(i)][k] == other) {
                        attached[k] += c.path.signedAttachedKg;
                        anyAttached = true;
                        break;
                    }
                }
            }
            if (!anyAttached) continue;
            const geometry::Vec3 centre = grid.centre[size_t(i)];
            geometry::Vec3 pull{};
            double totalPullMagN = 0.0;
            for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                if (attached[k] == 0.0) continue;
                const int neighbor = grid.neighbors[size_t(i)][k];
                if (contactDisconnected(i, neighbor)) continue;
                const double edgeLen = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].length;
                const geometry::Vec3 toward = grid.centre[size_t(neighbor)] - centre * dot(grid.centre[size_t(neighbor)], centre);
                const double span = length(toward);
                if (span > 0.0) {
                    const double rawPullN = attached[k] * forcePerMass;
                    const double cappedPullN = std::clamp(rawPullN, -localPullCapNPerM * edgeLen, localPullCapNPerM * edgeLen);
                    pull = pull + toward * (cappedPullN / span);
                    if (cappedPullN > 0.0) totalPullMagN += cappedPullN;
                }
            }
            if (totalPullMagN > 0.0) {
                ws.hasOutgoingSlab[size_t(i)] = 1;
                const double slabDrag = (totalPullMagN * astronomy::JulianYear) / (terminalSlabSpeed * grid.area[size_t(i)] * petrology::BasalDrag);
                ws.passiveDragScale[size_t(i)] = slabDrag;
            }
            ws.slabPull[size_t(i)] = pull;
        }
    });

    // Pass 2: deterministic gather of seaward trench-suction traction onto overriding plate
    // margin cells driven by rolling-back slabs (Conrad & Lithgow-Bertelloni 2004; Lallemand
    // et al. 2005; Heuret & Lallemand 2005; Schellart et al. 2007; Funiciello et al. 2008).
    // Mantle return-flow drag enters passiveDragScale (positive LHS diagonal) to keep
    // LidMomentum strictly SPD and bound rollback speed smoothly.
    forCells(n, workers, [&](int begin, int end) {
        for (int j = begin; j < end; ++j) {
            if (ws.cachedLid[size_t(j)] <= 0.0 || (!flow.openedCells.empty() && flow.openedCells[size_t(j)])) continue;
            const uint8_t deg = grid.degree[size_t(j)];
            const geometry::Vec3 centreJ = grid.centre[size_t(j)];
            geometry::Vec3 suction{};
            double suctionDrag = 0.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const int donor = grid.neighbors[size_t(j)][k];
                if (!ws.hasOutgoingSlab[size_t(donor)] || contactDisconnected(donor, j)) continue;
                const int edgeIdx = grid.cellEdges[size_t(j)][k];
                const grid::IcoEdge& edge = grid.edges[size_t(edgeIdx)];
                if (!(edge.length > 0.0)) continue;
                double attKg = 0.0;
                if (hasMass) {
                    const uint8_t dDeg = grid.degree[size_t(donor)];
                    for (uint8_t dk = 0; dk < dDeg; ++dk) {
                        if (grid.neighbors[size_t(donor)][dk] == j) {
                            attKg += mass[size_t(donor)][dk];
                            break;
                        }
                    }
                }
                const uint32_t pBegin = ws.pathStart[size_t(donor)], pEnd = ws.pathStart[size_t(donor + 1)];
                for (uint32_t pi = pBegin; pi < pEnd; ++pi) {
                    if (paths[pi].edge == edgeIdx) attKg += paths[pi].path.signedAttachedKg;
                }
                const double cappedPullN = std::clamp(attKg * forcePerMass,
                                                      -MaxNetSlabPullNPerM * edge.length,
                                                      MaxNetSlabPullNPerM * edge.length);
                if (!(cappedPullN > 0.0)) continue;
                const SlabDynamics dyn = slabDynamicsForContact(planet, flow, ws, donor, j, edge);
                const double suctionNPerM = slabTrenchSuctionNPerM(cappedPullN / edge.length,
                                                                   dyn.dipRad, dyn.rollbackPropensity);
                if (!(suctionNPerM > 0.0)) continue;
                const geometry::Vec3 towardDonor = grid.centre[size_t(donor)] - centreJ * dot(grid.centre[size_t(donor)], centreJ);
                const double span = length(towardDonor);
                if (span > 0.0) {
                    const double suctionN = suctionNPerM * edge.length;
                    suction = suction + towardDonor * (suctionN / span);
                    const double vCap = std::max(dyn.rollbackSpeedMPerYr, refRollbackFloorSpeed);
                    suctionDrag += (suctionN * astronomy::JulianYear) / (vCap * grid.area[size_t(j)] * petrology::BasalDrag);
                }
            }
            if (suctionDrag > 0.0) {
                ws.slabPull[size_t(j)] = ws.slabPull[size_t(j)] + suction;
                ws.passiveDragScale[size_t(j)] += suctionDrag;
            }
        }
    });
}

// Returns true when ws.lidWs->tangentVelocity and triStrain match the final committed velocity.
bool runAndersonPicard(planet::Planet& planet, const rheology::LidMomentumGeometry& geometry,
                       const rheology::LidMomentumForcing& forcing, core::Workers* workers, SphereRheologyWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const size_t nSize = size_t(n);
    auto& lidWs = *ws.lidWs;
    ws.lengthSquared.resize(nSize);
    ws.updated.resize(nSize);
    ws.aaLogX.resize(nSize);
    ws.aaPrevX.resize(nSize);
    ws.aaPrevF.resize(nSize);
    ws.aaActive.assign(nSize, 0);
    constexpr int MaxPicardPasses = 64;
    constexpr int AndersonM = SphereRheologyWorkspace::MaxAnderson;
    constexpr int GramEntries = SphereRheologyWorkspace::GramEntries;
    ws.aaX.resize(nSize);
    ws.aaF.resize(nSize);
    const int blocks = rheology::lidBlockCount(n);
    ws.gramBlocks.resize(size_t(blocks));
    ws.deltaSqBlocks.resize(size_t(blocks));
    core::Workers* workPool = n >= 2048 ? workers : nullptr;

    int aaCount = 0;
    std::array<int, AndersonM> aaOrder{};
    std::iota(aaOrder.begin(), aaOrder.end(), 0);
    double bestError = std::numeric_limits<double>::infinity();
    double prevError = std::numeric_limits<double>::infinity();
    int baseCgIters = 0, prevCgIters = 0;
    double rmsDeltaLogSinceMg = 0.0;
    bool stateMatchesBest = false;
    bool hasSavedBest = false;

    profile::StepProfile* prof = profile::activeProfile();
    for (int pass = 0; pass <= MaxPicardPasses; ++pass) {
        if (prof) prof->picardPasses.fetch_add(1, std::memory_order_relaxed);
        forCells(n, workers, [&](int begin, int end) {
            rheology::computeLidLengthSquaredBatch(begin, end, ws.cachedLid.data(), ws.rates.data(),
                                                   ws.strengthMeta.data(), ws.strengthLayers.data(),
                                                   ws.updated.data());
        });

        if (pass > 0) {
            const double error = rheology::lidMomentumForceErrorPrepared(grid, ws.updated, planet.lid.velocity, workers,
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
                    rheology::saveLidBestPicardState(lidWs, ws.rates, ws.bestRates, ws.updated, ws.bestLengths, workPool);
                    hasSavedBest = true;
                }
            }
            if (pass == MaxPicardPasses) {
                if (improved || !hasSavedBest) {
                    ws.lengthSquared.swap(ws.updated);
                    stateMatchesBest = true;
                    bestError = error;
                } else if (std::isfinite(bestError)) {
                    rheology::restoreLidBestTangentVelocity(lidWs);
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
                rheology::forLidBlocks(n, workPool, [&](int block, int first, int last) {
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
                            fp = !moved ? 0.0 : (core::approx::log(ws.updated[size_t(i)]) - xk);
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
                            ws.aaPrevF[size_t(i)] = core::approx::log(ws.updated[size_t(i)]) - xk;
                        }
                    }
                });
            }

            const double beta = spike ? 0.35
                : (error > prevError ? 0.40 : (usedAnderson && error < 10.0 && pass < 24 ? 1.0 : 0.65));
            ws.deltaSqBlocks.assign(size_t(blocks), 0.0);
            if (usedAnderson) {
                const double stepBound = (error > prevError || pass >= 24) ? 0.75 : 2.0;
                rheology::forLidBlocks(n, workPool, [&](int block, int first, int last) {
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
                            ws.updated[size_t(i)] = (nextLog == prevLog) ? ws.lengthSquared[size_t(i)] : core::approx::exp(nextLog);
                            const double d = nextLog - prevLog;
                            sumSq += d * d;
                        }
                    }
                    ws.deltaSqBlocks[size_t(block)] = sumSq;
                });
            } else {
                // Flush stale Anderson subspace on severe spikes so non-smooth yield-knee
                // oscillations damp out cleanly (Walker & Ni 2011; Rudi et al. 2020).
                if (spike) aaCount = 0;
                else if (aaCount > 0) --aaCount;
                rheology::forLidBlocks(n, workPool, [&](int block, int first, int last) {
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
                                ws.updated[size_t(i)] = core::approx::exp(nextLog);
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
                    ws.aaLogX[size_t(i)] = ws.updated[size_t(i)] > 0.0 ? core::approx::log(ws.updated[size_t(i)]) : 0.0;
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
        rheology::solveLidMomentumPrepared(grid, ws.lengthSquared, planet.lid.velocity, workers, ws.rates,
                                           geometry, forcing, lidWs,
                                           {tolScale, rebuildMg, pass > 0, false, &cgIters, false});
        if (pass == 0) baseCgIters = std::max(4, cgIters);
        else if (tolScale <= 1.5 && baseCgIters <= 4) baseCgIters = std::max(4, cgIters);
        prevCgIters = cgIters;
    }

    rheology::recoverLidShearRates(grid, geometry, forcing, lidWs, ws.lengthSquared, ws.rates, stateMatchesBest, workers);
    rheology::projectLidVelocity(grid, geometry, lidWs, planet.lid.velocity, workers);
    return stateMatchesBest;
}

void updateDamageAndRates(planet::Planet& planet, double dtYears, core::Workers* workers, SphereRheologyWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasDamage = planet.tectonics.damage.size() == size_t(n);
    ws.plasticFrac.assign(size_t(n), 0.0);
    if (hasDamage) {
        ws.damageScratch.assign(size_t(n), 0.0f);
        ws.damageActive.assign(size_t(n), 0);
    }
    // Continuum nonlocal strain regularization over local lithospheric thickness H
    // (Bazant & Jirasek 2002 §2.1 Eq. 5, Gaussian weight alpha(r) = exp(-(2 r / H)^2);
    // Bercovici & Ricard 2014, credits/planet.md), without arbitrary mesh or strain cutoffs.
    const double hSpacing = std::max(1.0, grid.meanSpacing);
    const double h2 = hSpacing * hSpacing;
    const double invH2 = 1.0 / h2;
    forCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[size_t(i)];
            if (thickness <= 0.0) continue;
            const auto& r = ws.rates[size_t(i)];
            planet.lid.strainRate[size_t(i)] = float(r.strain);
            planet.lid.shearRate[size_t(i)] = float(r.shear);
            planet.lid.divergence[size_t(i)] = float(r.divergence);
            planet.lid.viscosity[size_t(i)] = float(ws.lengthSquared[size_t(i)] * petrology::BasalDrag / (thickness * petrology::LithosphereViscosity));
            double nbrStrainSum = 0.0;
            int nbrSolid = 0;
            const uint8_t deg = grid.degree[size_t(i)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[size_t(i)][k];
                if (ws.cachedLid[size_t(nb)] <= 0.0) continue;
                nbrStrainSum += ws.rates[size_t(nb)].strain;
                ++nbrSolid;
            }
            const double gaussWeight = core::approx::exp(-4.0 * h2 / (thickness * thickness));
            const double effStrain = nbrSolid > 0
                ? (r.strain + gaussWeight * nbrStrainSum) / (1.0 + double(nbrSolid) * gaussWeight)
                : r.strain;
            const double extShare = extensionShareFor(r);
            const double old = hasDamage ? std::clamp(double(planet.tectonics.damage[size_t(i)]), 0.0, 1.0) : 0.0;
            const auto evo = rheology::lidDamageEvolution(ws.strengthMeta[size_t(i)], ws.strengthLayers[size_t(i)],
                                                effStrain / astronomy::JulianYear, extShare,
                                                ws.surfaceKelvin[size_t(i)], ws.localMantleK[size_t(i)],
                                                old, dtYears, double(planet.crust.magmaShare[size_t(i)]));
            ws.plasticFrac[size_t(i)] = r.strain > 0.0 ? std::clamp(evo.plasticStrainPerSecond * astronomy::JulianYear / r.strain, 0.0, 1.0) : 0.0;
            if (hasDamage) {
                ws.damageScratch[size_t(i)] = float(evo.nextDamage);
                ws.damageActive[size_t(i)] = (evo.plasticStrainPerSecond > 0.0) ? 1 : 0;
            }
        }
    });
    ws.anyContinentalRiftCandidate = false;
    {
        const int blocks = rheology::lidBlockCount(n);
        ws.deltaSqBlocks.assign(size_t(blocks), 0.0);
        rheology::forLidBlocks(n, n >= 2048 ? workers : nullptr, [&](int block, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (planet.crust.felsic[size_t(i)] > 0.0) {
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
        // Nonlocal damage diffusion over local lithospheric thickness H at its own Bercovici & Ricard (2014)
        // healing rate, bounded strictly by the exact explicit graph-Laplacian CFL stability limit 1 / deg.
        forCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = ws.cachedLid[size_t(i)];
                if (thickness <= 0.0) continue;
                double d = double(ws.damageScratch[size_t(i)]);
                if (ws.damageActive[size_t(i)]) {
                    const uint8_t deg = grid.degree[size_t(i)];
                    const double recRate = rheology::lidDamageRecoveryPerYear(ws.surfaceKelvin[size_t(i)], ws.localMantleK[size_t(i)]);
                    const double regWeight = std::min(1.0 / double(deg), (thickness * thickness) * invH2 * recRate * dtYears);
                    if (regWeight > 0.0) {
                        double nbrSum = 0.0;
                        int nbrCount = 0;
                        for (uint8_t k = 0; k < deg; ++k) {
                            const int nb = grid.neighbors[size_t(i)][k];
                            if (ws.cachedLid[size_t(nb)] <= 0.0 || !ws.damageActive[size_t(nb)]) continue;
                            nbrSum += double(ws.damageScratch[size_t(nb)]);
                            ++nbrCount;
                        }
                        if (nbrCount > 0) d = flerp(d, nbrSum / double(nbrCount), regWeight);
                    }
                }
                planet.tectonics.damage[size_t(i)] = float(std::clamp(d, 0.0, 1.0));
            }
        });
    }
}

void projectEdgeFluxAndContact(const planet::Planet& planet, const rheology::LidMomentumGeometry& geometry,
                               core::Workers* workers, SphereRheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState) {
    const grid::IcoGrid& grid = *planet.grid;
    const int edgeCount = int(grid.edges.size());
    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const grid::IcoEdge& edge = grid.edges[size_t(e)];
            if (ws.cachedLid[size_t(edge.left)] <= 0.0 || ws.cachedLid[size_t(edge.right)] <= 0.0) {
                flow.flux[size_t(e)] = 0.0;
                continue;
            }
            const geometry::Vec3 mid = normalized(grid.centre[size_t(edge.left)] + grid.centre[size_t(edge.right)]);
            const geometry::Vec3 left = parallelTransport(planet.lid.velocity[size_t(edge.left)], grid.centre[size_t(edge.left)], mid);
            const geometry::Vec3 right = parallelTransport(planet.lid.velocity[size_t(edge.right)], grid.centre[size_t(edge.right)], mid);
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
    const bool hasElevation = !planet.topography.elevation.empty();
    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool planetHasOcean = planet.ocean.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    constexpr double InvJulianYear = 1.0 / astronomy::JulianYear;
    constexpr double InvBasalDrag = 1.0 / petrology::BasalDrag;
    forCells(nCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[size_t(i)];
            if (thickness <= 0.0) {
                ws.updated[size_t(i)] = 0.0;
                continue;
            }
            const bool weakened = (hasDamage && planet.tectonics.damage[size_t(i)] > 0.0f)
                || (hasFaultSlip && planet.tectonics.faultPlasticSlipM[size_t(i)] > 0.0f);
            if (!weakened) {
                ws.updated[size_t(i)] = ws.lengthSquared[size_t(i)];
                continue;
            }
            const double craton = cratonShareAt(planet, size_t(i));
            const double localFriction = effectiveColumnFriction(planet, size_t(i), planetHasOcean, hasElevation, hasAltered);
            const double felsicM = planet.crust.felsic[size_t(i)] / grid.area[size_t(i)];
            const auto intact = rheology::prepareLidStrengthProfile(
                ws.surfaceKelvin[size_t(i)], thickness, localFriction,
                craton, 0.0, ws.localMantleK[size_t(i)], felsicM, minLidMaxVisc, 1.0, 0.0);
            const auto& r = ws.rates[size_t(i)];
            const double extShare = extensionShareFor(r);
            const double intactVisc = rheology::lidViscosityForStrain(intact.meta, intact.layers,
                                                                      r.strain * InvJulianYear, extShare);
            ws.updated[size_t(i)] = std::max(ws.lengthSquared[size_t(i)], thickness * intactVisc * InvBasalDrag);
        }
    });
    rheology::lidContactCompression(grid, ws.updated, planet.lid.velocity, flow.compression, geometry, workers,
                                    ws.plasticFrac, flow.localizedClosing, ws.lidWs.get(), reuseCachedState,
                                    flow.localizedOpening);
}

} // namespace

void solveSphereRheology(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers,
                         LidFlow& flow, SphereRheologyWorkspace* externalWs) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    SphereRheologyWorkspacePtr localWs;
    SphereRheologyWorkspace* wsPtr = externalWs;
    if (!wsPtr) {
        localWs = makeSphereRheologyWorkspace();
        wsPtr = localWs.get();
    } else if (!wsPtr->lidWs) {
        wsPtr->lidWs = rheology::makeLidMomentumWorkspace();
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
    if (!geometry) geometry = rheology::prepareLidMomentumGeometry(grid, workers);
    const auto& forcing = rheology::prepareLidMomentumForcing(grid, ws.cachedLid, ws.basalTarget, ws.columnStress,
                                                              ws.slabPull, *geometry, ws.basalDragScale, workers,
                                                              *ws.lidWs, ws.passiveDragScale, ws.triCompliance);
    const bool reuseCachedState = runAndersonPicard(planet, *geometry, forcing, workers, ws);
    updateDamageAndRates(planet, dtYears, workers, ws);
    projectEdgeFluxAndContact(planet, *geometry, workers, ws, flow, reuseCachedState);
}

LidFlow solveSphereRheology(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers) {
    LidFlow flow;
    solveSphereRheology(planet, dtYears, lidHeat, workers, flow, nullptr);
    return flow;
}

} // namespace derivean::sim
