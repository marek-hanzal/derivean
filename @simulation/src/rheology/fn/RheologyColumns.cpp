#include "rheology/fn/RheologyInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/fn/Exact.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "petrology/fn/CrustHydration.hpp"
#include "petrology/fn/MagmaComposition.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/LidCooling.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::rheology {
namespace {

LidColumnStress columnStressFromLoad(const planet::Planet& planet, int cell, const tectonics::ColumnLoad& load,
                                     double dtYears) {
    const double potential = load.potential * astronomy::JulianYear / petrology::BasalDrag;
    // Linearized crustal thickening restoring stiffness dG/dln(h_c) (England & McKenzie 1982;
    // Ghosh et al. 2009; Hughes 2000 §4.2, credits/planet.md): gravitational/isostatic mass
    // conservation does not relax on the elastic Maxwell timescale tau_M = eta / G, so exact
    // Crank-Nicolson midpoint linearization integrates over 0.5 * dtYears (giving 0.5 * dt * 2G = dt * G,
    // guaranteeing |div(u)| * dt <= 1 without P1 volumetric over-stiffening on long steps).
    const double mobile = 1.0 - planet.crust.magmaShare[std::size_t(cell)];
    const double restoring = load.restoringPotential * astronomy::JulianYear / petrology::BasalDrag;
    const double horizonYears = std::max(0.0, dtYears);
    return {potential, horizonYears * mobile * std::max(0.0, restoring)};
}

} // namespace

// Exact Byerlee (1978) + Brace & Kohlstedt (1980) hydrostatic pore-pressure effective friction:
// mu_eff = ByerleeHighFriction * (1 - lambda_hyd * rho_w / rho_m), where lambda_hyd in [0, 1]
// is actual submarine or hydrothermally altered-crust saturation.
double effectiveColumnFriction(const planet::Planet& planet, std::size_t cell,
                               bool planetHasOcean, bool hasElevation, bool hasAltered) {
    constexpr double SaturatedHydratedWaterM = petrology::CrustHydrationDepthM * petrology::BasaltDensity
        * petrology::HydratedBasaltWaterFraction / physics::LiquidEquivalentDensity;
    constexpr double HydrostaticPoreRatio = physics::SeawaterDensity / petrology::MantleDensity;
    const double marineSat = (planetHasOcean && hasElevation && ocean::marineLevelAt(planet.ocean, planet.topography.elevation, cell) != ocean::DryWaterLevel)
        ? 1.0 : 0.0;
    const double hydratedM = hasAltered
        ? (planet.crust.alteredCrust[cell].shallowWater + planet.crust.alteredCrust[cell].buriedWater) / planet.grid->area[cell]
        : 0.0;
    const double alteredSat = std::clamp(hydratedM / SaturatedHydratedWaterM, 0.0, 1.0);
    const double saturation = std::max(marineSat, alteredSat);
    return petrology::ByerleeHighFriction * (1.0 - saturation * HydrostaticPoreRatio);
}

void prepareColumnsAndProfiles(planet::Planet& planet, double dtYears, tectonics::LidHeat lidHeat,
                               core::Workers* workers, LidFlow& flow, RheologyWorkspace& ws,
                               SlabForcingFn slabForcing) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    ws.surfaceKelvin.resize(nSize);
    ws.localMantleK.resize(nSize);
    ws.rates.assign(nSize, LidStrain{});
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
            conductance += grid.area[std::size_t(i)] / std::max(lidHeat.boundaryM, tectonics::lithosphereDepthAt(planet, std::size_t(i)));
            area += grid.area[std::size_t(i)];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
    }

    const mantle::MantleSampleCache mantleCache = mantle::prepareMantleSampleCache(planet.mantle);
    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const mantle::MantleSample mantle = mantle::sampleMantleAt(planet.mantle, grid.centre[std::size_t(i)],
                                                                       (*planet.mantleCellSamples)[std::size_t(i)], mantleCache);
            const double localSurface = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mantle.temp;
            const double ambientK = planet.state.mantlePotentialKelvin + mantle.temp;
            ws.surfaceKelvin[std::size_t(i)] = localSurface;
            ws.localMantleK[std::size_t(i)] = ambientK;
            const double melt = petrology::primordialMeltFraction(localSurface);
            const double priorThickness = tectonics::lithosphereDepthAt(planet, std::size_t(i));
            const double energy = lidEnergy != 0.0 ? lidEnergy / std::max(lidHeat.boundaryM, priorThickness) : 0.0;
            tectonics::stepLid(planet, std::size_t(i), localSurface, energy, seconds, ambientK, mantle.temp);
            planet.mantleTemp[std::size_t(i)] = float(mantle.temp);
            planet.crust.magmaShare[std::size_t(i)] = float(melt);
            if (melt > 0.35) planet.crust.meltTime[std::size_t(i)] = float(planet.time);

            const double thickness = tectonics::lithosphereDepthAt(planet, std::size_t(i));
            ws.cachedLid[std::size_t(i)] = thickness;
            ws.basalTarget[std::size_t(i)] = mantle.velocity;
            if (!ws.slabPull.empty() && (priorThickness <= 0.0 || thickness <= 0.0)) {
                if (hasDeepPull) planet.tectonics.slabPullMass[std::size_t(i)] = {};
                flow.openedCells[std::size_t(i)] = 1;
            }
            if (thickness <= 0.0) {
                planet.lid.velocity[std::size_t(i)] = {};
                planet.lid.divergence[std::size_t(i)] = planet.lid.shearRate[std::size_t(i)] = planet.lid.strainRate[std::size_t(i)] = 0.0f;
                planet.lid.viscosity[std::size_t(i)] = 0.0f;
                ws.columnStress[std::size_t(i)] = {};
                flow.columnLoads[std::size_t(i)] = {};
            } else {
                const auto load = tectonics::columnLoadAt(planet, std::size_t(i));
                flow.columnLoads[std::size_t(i)] = load;
                ws.rates[std::size_t(i)].strain = priorThickness > 0.0 ? double(planet.lid.strainRate[std::size_t(i)]) : 1.0e-15 * astronomy::JulianYear;
                ws.rates[std::size_t(i)].divergence = priorThickness > 0.0 ? double(planet.lid.divergence[std::size_t(i)]) : 0.0;
            }
        }
    });

    ws.basalDragScale.resize(nSize);
    ws.passiveDragScale.assign(nSize, 0.0);
    ws.triCompliance.assign(grid.triangles.size(), 1.0);
    ws.donorStressGuide.assign(nSize, 0.0);
    ws.strengthMeta.resize(nSize);
    ws.strengthLayers.resize(nSize);

    if (slabForcing && hasPull) {
        const SlabForcingView view{ws.cachedLid, ws.basalTarget, ws.localMantleK, flow.columnLoads, flow.openedCells};
        SlabForcingResult out{ws.slabPull, ws.passiveDragScale, ws.triCompliance, ws.donorStressGuide};
        slabForcing(planet, view, out, workers);
    }

    const bool planetHasOcean = planet.ocean.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    // Poiseuille-Couette asthenospheric channel traction (Hoink & Lenardic 2010 §4.1 Eqs. 11-12;
    // Conrad & Lithgow-Bertelloni 2006; Paulson & Richards 2009; Mitrovica & Forte 2004;
    // Dziewonski & Anderson 1981 PREM; Stein & Stein 1992 GDH1; Hirth & Kohlstedt 2003 Table 1;
    // Turcotte & Schubert 2014 §6.21; Moresi & Solomatov 1998).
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
    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double craton = tectonics::cratonShareAt(planet, std::size_t(i));
            const double ambientK = ws.localMantleK[std::size_t(i)];
            const double thickness = ws.cachedLid[std::size_t(i)];
            const double rawAsthRatio = core::approx::exp(WetOlivineEffActK * (1.0 / std::max(500.0, ambientK) - 1.0 / mantle::ReferenceMantleKelvin));
            const double localViscRatio = std::clamp(rawAsthRatio, minLocalViscRatio, maxLocalViscRatio);
            const double geomChannelM = std::max(MinAsthChannelM, mantle::AsthenosphereBaseM - thickness);
            const double shearChannelM = std::max(MinAsthChannelM, geomChannelM * blDepthRatio);
            ws.basalDragScale[std::size_t(i)] = PoiseuilleCouetteFactor * localViscRatio * (RefOceanChannelM / shearChannelM);
            if (thickness > 0.0) {
                const double cellDamage = hasDamage ? std::clamp(double(planet.tectonics.damage[std::size_t(i)]), 0.0, 1.0) : 0.0;
                const double localFriction = effectiveColumnFriction(planet, std::size_t(i), planetHasOcean, hasElevation, hasAltered);
                const double felsicM = planet.crust.felsic[std::size_t(i)] / grid.area[std::size_t(i)];
                const double guideScale = 1.0 - ws.donorStressGuide[std::size_t(i)];
                const double effDamage = cellDamage * guideScale;
                const double faultFloor = std::min(1.0, petrology::MinFaultFriction / std::max(petrology::MinFaultFriction, localFriction));
                const double rawInherited = hasFaultSlip
                    ? std::max(faultFloor, inheritedFaultStrengthShare(double(planet.tectonics.faultPlasticSlipM[std::size_t(i)])))
                    : 1.0;
                const double inheritedFault = flerp(1.0, rawInherited, guideScale);
                const double localAnomalyK = std::max(0.0, ws.localMantleK[std::size_t(i)] - planet.state.mantlePotentialKelvin);
                prepareLidStrengthProfileInto(
                    ws.surfaceKelvin[std::size_t(i)], thickness, localFriction,
                    ws.strengthMeta[std::size_t(i)], ws.strengthLayers[std::size_t(i)],
                    craton, effDamage, ambientK, felsicM, minLidMaxVisc, inheritedFault, localAnomalyK);
                ws.columnStress[std::size_t(i)] = columnStressFromLoad(planet, i, flow.columnLoads[std::size_t(i)], dtYears);
            } else {
                ws.strengthMeta[std::size_t(i)] = {};
            }
        }
    });
}

} // namespace derivean::rheology
