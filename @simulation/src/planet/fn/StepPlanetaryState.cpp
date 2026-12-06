#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetEvolution.hpp"

#include "astronomy/constant/Sky.hpp"
#include "astronomy/fn/DeepTime.hpp"
#include "carbon/fn/Carbon.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "glaciology/fn/StepGlaciology.hpp"
#include "mantle/fn/CoreHeat.hpp"
#include "ocean/constant/Salinity.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/StepPlanetHeat.hpp"
#include "planet/fn/SurfacePhase.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/WaterPhase.hpp"
#include "radiation/type/HeatContext.hpp"
#include "rheology/fn/LidConductance.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::planet {
namespace {

constexpr double ModernOceanVolumeM3 = 1.335e18; // Eakins & Sharman (2010) / ETOPO1 (cf. 1.332e18 in Charette & Smith 2010)
constexpr double TargetOceanSaltKg = ocean::MatureSalinity * ModernOceanVolumeM3; // ~4.67e19 kg dissolved ocean salts
constexpr double HaliteSaturationKgM3 = 350.0;   // NaCl brine saturation ceiling (~350 kg/m^3)
constexpr double ReferenceFelsicM3 = 7.0e18;     // ~35 km x 40% continental crust
constexpr double ReferenceLandFraction = 0.292;  // Eakins & Sharman (2010) / ETOPO1 modern Earth subaerial land fraction
constexpr double MarineSaltResidenceMyr = 150.0; // Myr, marine NaCl weathering-evaporite residence time (Holland 1978; Hay et al. 2006)

void clearStrandedContinentalIce(Planet& planet, bool localSurface) {
    if (!(planet.ledger.iceSheetWater > 0.0) && planet.ice.thicknessM.empty()) return;
    if (planet.ledger.iceSheetWater > 0.0) {
        if (planet.climate.surfaceKelvin >= radiation::WaterCriticalKelvin) {
            // Above T_crit (L_v = 0), release stranded ice directly into supercritical steam
            // without creating transient liquid water on a >1800 K magma ocean.
            planet.ledger.iceSheetWater = 0.0;
        } else {
            const double melt = planet.ledger.iceSheetWater;
            if (localSurface && !planet.ocean.marineCellM3.empty()) {
                const double marineSum = std::accumulate(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(), 0.0);
                if (marineSum > 0.0) {
                    const double scale = 1.0 + melt / marineSum;
                    for (double& cell : planet.ocean.marineCellM3) cell *= scale;
                } else {
                    const double share = melt / double(planet.ocean.marineCellM3.size());
                    for (double& cell : planet.ocean.marineCellM3) cell += share;
                }
            }
            planet.ledger.iceSheetWater = 0.0;
            planet.ocean.surfaceWater += melt;
        }
    }
    if (planet.grid) glaciology::clearIceState(planet.ice, size_t(planet.grid->cells));
}

} // namespace

void seedInitialPlanetaryState(Planet& planet) {
    const uint64_t s = core::stream(planet.seed, 0x45564f4cULL); // "EVOL"
    planet.ocean.salinity = 0.0;
    planet.ledger.oceanSaltKg = 0.0;
    planet.ledger.iceSheetWater = 0.0;
    if (planet.grid) glaciology::clearIceState(planet.ice, size_t(planet.grid->cells));

    // Year Zero represents a freshly differentiated post-giant-impact (post-Theia)
    // Earth with a ~96-99% molten silicate mantle down to the core-mantle boundary
    // (Lebrun et al. 2013; CHILI Protocol v1.0, Lichtenberg et al. 2026).
    PlanetaryState& st = planet.state;
    st.co2Bar = core::ranged(core::hash(s, 2), 10.0, 22.0); // initial atmospheric CO2 before shallow magma-ocean outgassing (~35-47 bar post-solidification; Sleep & Zahnle 2001)
    st.mantlePotentialKelvin = core::ranged(core::hash(s, 1), 3900.0, 4100.0);
    st.coreKelvin = core::ranged(core::hash(s, 3), 5150.0, 5350.0); // post-Theia superheated liquid Fe-Ni core at CMB (Nimmo 2015)
    st.innerCoreRadiusM = mantle::innerCoreRadiusM(st.coreKelvin);
    st.magneticFieldMicroT = 0.0;
    st.magneticPolarity = 1;
    st.reversalFactor = 0.0;
    st.cmbHeatFlux = 0.0;
    st.bondAlbedo = 0.10; // CHILI Protocol v1.0 molten magma ocean baseline before initializePlanetHeat
    st.milankovitchForcing = 1.0;
    st.milankovitch65NAnomalyWm2 = 0.0;
    st.snowballActive = false;
    st.capCarbonatePulseM = 0.0;
    st.magmaOceanClosed = false;
    st.oxygenBar = 0.0;
    st.lithosphereM = 0.0;
    st.felsicMaturity = 0.0;
    st.marineBio = 0.0;
    st.landFlora = 0.0;
    st.pelagicChalk = 0.0;
    { auto cctx = planetCarbonContext(planet); carbon::seedCarbon(cctx); }
    initializePlanetHeat(planet);
}

tectonics::LidHeat stepPlanetaryState(Planet& planet, double dtYears, core::Workers* workers) {
    if (dtYears <= 0.0) return {};
    planet.ice.lastSolveConverged = true;
    const auto conductance = rheology::lidConductance(planet.grid.get(), planet.lid.solidLid, planet.state.lithosphereM, workers);
    tectonics::LidHeat heat;
    const bool localSurface = planet.grid && planet.ocean.marineCellM3.size() == size_t(planet.grid->cells)
                           && planet.hydrology.freshwaterCellM3.size() == size_t(planet.grid->cells);

    // Update felsic continental maturity from conserved continental felsic rock inventory.
    if (!planet.crust.felsic.empty()) {
        double felsicM3 = 0.0;
        for (double v : planet.crust.felsic) felsicM3 += v;
        if (planet.crust.sediment.size() == planet.crust.felsic.size())
            for (double v : planet.crust.sediment) felsicM3 += v;
        planet.state.felsicMaturity = std::clamp(felsicM3 / ReferenceFelsicM3, 0.0, 1.0);
    }

    // Backward-compatible seed of conserved dissolved salt mass when fixtures preset salinity directly.
    const double initialMarineM3 = std::max(0.0, planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume);
    if (planet.ledger.oceanSaltKg <= 0.0 && planet.ocean.salinity > 0.0 && initialMarineM3 > 0.0)
        planet.ledger.oceanSaltKg = planet.ocean.salinity * initialMarineM3;

    // Fixed 1 Myr substep chunks plus a shorter remainder preserve exact prefix consistency across ages.
    // Precompute spatial heat context once outside the substep loop, refreshing if ocean wetness
    // or magma-ocean closure flips mid-step so multi-Myr steps stay prefix-consistent.
    radiation::HeatContext heatCtx = planetHeatContext(planet);
    bool prevClosed = planet.state.magmaOceanClosed;
    bool prevWet = planet.ocean.surfaceWater > 0.0;
    constexpr double MaxSubstepYears = 1.0 * chronology::Myr;
    const size_t nIce = (planet.grid && planet.topography.elevation.size() == size_t(planet.grid->cells)) ? size_t(planet.grid->cells) : 0;
    const bool multiSubstep = dtYears > MaxSubstepYears && nIce > 0;
    std::vector<double> ablationAccM3, basalSlideAccM, basalMeltAccM;
    bool anyGlaciologyStep = false;
    const auto resetIceAcc = [&] {
        if (!anyGlaciologyStep) return;
        std::fill(ablationAccM3.begin(), ablationAccM3.end(), 0.0);
        std::fill(basalSlideAccM.begin(), basalSlideAccM.end(), 0.0);
        std::fill(basalMeltAccM.begin(), basalMeltAccM.end(), 0.0);
        anyGlaciologyStep = false;
    };
    double curTime = planet.time, remaining = dtYears, totalElapsedYr = 0.0;

    while (remaining > 0.0) {
        const double dtYr = std::min(MaxSubstepYears, remaining);
        remaining -= dtYr;
        totalElapsedYr += dtYr;
        const double dtMyr = dtYr / chronology::Myr;
        const double dtSec = dtYr * astronomy::JulianYear;
        const double midTime = curTime + 0.5 * dtYr;
        const astronomy::MilankovitchState mil = astronomy::milankovitchAveraged(planet.seed, midTime, dtYr);
        planet.state.milankovitchForcing = mil.orbitalForcingFactor;
        planet.state.milankovitch65NAnomalyWm2 = mil.insolation65NAnomalyWm2;
        // Snapshot pre-melt surface enthalpy before exchanging glacial ice-sheet water with the
        // ocean so stepPlanetHeat draws/releases the exact fusion + meltwater enthalpy of
        // deltaIceWaterM3 without double-counting on the next substep.
        const double preIceSurfaceE = surfaceEnthalpyJm2(planet);
        if (planet.state.magmaOceanClosed) {
            if (nIce > 0) {
                glaciology::GlaciologyContext gctx{
                    .grid = *planet.grid, .elevation = planet.topography.elevation, .mantleTemp = planet.mantleTemp,
                    .geotherm = planet.crust.geotherm, .precipitation = planet.climate.precipitation, .temperature = planet.climate.temperature,
                    .ocean = planet.ocean, .freshwaterLevel = planet.hydrology.freshwaterLevel, .freshwaterCellM3 = planet.hydrology.freshwaterCellM3,
                    .freshwaterVolumeM3 = &planet.hydrology.freshwaterVolume, .ice = planet.ice, .iceSheetWaterM3 = planet.ledger.iceSheetWater,
                    .co2Bar = planet.state.co2Bar, .oxygenBar = planet.state.oxygenBar, .surfacePressurePa = planet.state.surfacePressurePa,
                    .surfaceKelvin = planet.climate.surfaceKelvin, .tropopauseKelvin = planetTropopauseKelvin(planet),
                    .surfaceThermalResponse = planet.state.surfaceThermalResponse, .mantlePotentialKelvin = planet.state.mantlePotentialKelvin,
                    .localSurface = localSurface, .obliquityRad = mil.obliquityRad, .eccentricity = mil.eccentricity, .precessionPhaseRad = mil.precessionPhaseRad,
                };
                glaciology::stepGlaciology(gctx, dtYr, workers);
            }
            if (!planet.ice.lastSolveConverged) return heat;
            if (multiSubstep) {
                if (!anyGlaciologyStep) {
                    ablationAccM3.assign(nIce, 0.0); basalSlideAccM.assign(nIce, 0.0); basalMeltAccM.assign(nIce, 0.0);
                    anyGlaciologyStep = true;
                }
                for (size_t i = 0; i < nIce; ++i) {
                    if (i < planet.ice.ablationMeltM3Yr.size()) ablationAccM3[i] += planet.ice.ablationMeltM3Yr[i] * dtYr;
                    if (i < planet.ice.basalSlideSpeedMYr.size()) basalSlideAccM[i] += double(planet.ice.basalSlideSpeedMYr[i]) * dtYr;
                    if (i < planet.ice.basalMeltMYr.size()) basalMeltAccM[i] += double(planet.ice.basalMeltMYr[i]) * dtYr;
                }
            }
        } else {
            clearStrandedContinentalIce(planet, localSurface);
            resetIceAcc();
        }
        if (planet.state.magmaOceanClosed != prevClosed || (planet.ocean.surfaceWater > 0.0) != prevWet) {
            heatCtx = planetHeatContext(planet);
            prevClosed = planet.state.magmaOceanClosed;
            prevWet = planet.ocean.surfaceWater > 0.0;
        }
        heatCtx.freezeK = std::clamp(273.15 - 0.054 * std::max(0.0, planet.ocean.salinity), 252.0, 273.15);
        const auto before = localSurface ? surfacePhaseBoundary(planet) : SurfacePhaseBoundary{};
        const auto flux = stepPlanetHeatWithPriorEnthalpy(
            planet, midTime, dtSec, conductance, &heatCtx, nullptr, nullptr, &preIceSurfaceE);
        if (localSurface && before.liquidM3 != planet.ocean.surfaceWater)
            exchangeSurfacePhase(planet, before, workers);
        // If Red Giant remelting reopened the magma ocean during this substep, clear any remaining
        // continental ice conservatively so no ice persists on an open magma ocean.
        if (!planet.state.magmaOceanClosed) { clearStrandedContinentalIce(planet, localSurface); resetIceAcc(); }
        heat.meanEnergy += flux.conductive * dtSec;
        heat.boundaryM = flux.mantleBoundaryM;

        // Conserved dissolved marine salt mass (Holland 1978; Knauth 2005; Hay et al. 2006).
        const double marineM3 = std::max(0.0, planet.ocean.surfaceWater - planet.hydrology.freshwaterVolume);
        const double condFrac = planet.ledger.waterInventory > 0.0
            ? planet.ocean.surfaceWater / planet.ledger.waterInventory : 0.0;
        if (condFrac > 1e-4 && marineM3 > 0.0) {
            double landFrac = ReferenceLandFraction * std::clamp(planet.state.felsicMaturity, 0.0, 1.0);
            if (planet.grid && planet.ocean.oceanWet.size() == size_t(planet.grid->cells)) {
                double landA = 0.0, totalA = 0.0;
                const auto& g = *planet.grid;
                for (size_t i = 0; i < size_t(g.cells); ++i) {
                    totalA += g.area[i];
                    if (planet.ocean.oceanWet[i] == 0) landA += g.area[i];
                }
                if (totalA > 0.0) landFrac = std::clamp(landA / totalA, 0.0, 1.0);
            }
            // Held & Soden (2006) radiative-convective hydrological runoff scaling (~2.3%/K = (e_s/e_s0)^(1/3)).
            static const double refSatPa = radiation::saturatedWaterPressurePa(288.0);
            const double runoffScale = core::exact::cbrt(
                std::max(0.0, radiation::saturatedWaterPressurePa(std::clamp(planet.climate.surfaceKelvin, 180.0, 373.15)) / refSatPa));
            const double seafloorRatePerMyr = (1.0 - landFrac) / (ocean::SalinityTime / chronology::Myr);
            const double shelfRatePerMyr = (landFrac / ReferenceLandFraction) * runoffScale / MarineSaltResidenceMyr;
            const double saltDeficit = std::max(0.0, TargetOceanSaltKg - planet.ledger.oceanSaltKg);
            planet.ledger.oceanSaltKg += saltDeficit
                * -core::exact::expm1(-(seafloorRatePerMyr + shelfRatePerMyr) * condFrac * dtMyr);
        }
        planet.ocean.salinity = marineM3 > 0.0
            ? std::min(HaliteSaturationKgM3, planet.ledger.oceanSaltKg / marineM3)
            : 0.0;

        curTime += dtYr;
    }
    if (multiSubstep && anyGlaciologyStep && planet.state.magmaOceanClosed && totalElapsedYr > 0.0) {
        const double invDt = 1.0 / totalElapsedYr;
        planet.ice.ablationMeltM3Yr.resize(nIce);
        planet.ice.basalSlideSpeedMYr.resize(nIce);
        planet.ice.basalMeltMYr.resize(nIce);
        for (size_t i = 0; i < nIce; ++i) {
            planet.ice.ablationMeltM3Yr[i] = ablationAccM3[i] * invDt;
            planet.ice.basalSlideSpeedMYr[i] = float(basalSlideAccM[i] * invDt);
            planet.ice.basalMeltMYr[i] = float(basalMeltAccM[i] * invDt);
        }
    }
    return heat;
}

} // namespace derivean::planet
