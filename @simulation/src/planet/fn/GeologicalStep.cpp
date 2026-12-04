#include "planet/fn/SurfaceContext.hpp"
#include "planet/fn/PlanetInternal.hpp"

#include "carbon/fn/Carbon.hpp"
#include "coast/fn/CoastErosion.hpp"
#include "aeolian/fn/AeolianWind.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "channels/fn/RiverWater.hpp"
#include "hydrology/fn/Rivers.hpp"
#include "impacts/fn/Impacts.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/SeaLevel.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustWater.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <utility>
#include <vector>

namespace derivean::planet {

void runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                       tectonics::TectonicsScratch* tectonicsScratch, spectral::SpectralWorkspace* spectralWs,
                       MantleFeedbackScratch& feedback) {
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->steps.fetch_add(1, std::memory_order_relaxed);
    { auto rctx = planetRiverWaterContext(planet); channels::drainRivers(rctx); }
    const double previous = planet.time;
    const bool wasWet = planet.ocean.surfaceWater > 0.0;
    const double potential = planet.state.mantlePotentialKelvin;
    const double surface = planet.climate.surfaceKelvin;
    {
        profile::ScopedTimer timer(prof ? &prof->mantleUs : nullptr);
        tectonics::projectTectonicFeedbackToMantle(planetMantleFeedbackInput(planet), mantle::mantleBoundaryDepth(potential, surface, mobileLidShareFor(planet)),
                                                   feedback.conductance, feedback.slabCooling,
                                                   &feedback.plateVelEast, &feedback.plateVelNorth,
                                                   &feedback.crustalHeatFlux, workers);
        // Lateral insulation of the solid lid starts when the magma ocean
        // has sealed. The liquid convection branch retains its own heat closure.
        mantle::MantleLidCooling cooling{{}, 0.0, potential, surface, planet.state.magmaOceanClosed, {}};
        if (planet.state.magmaOceanClosed) {
            cooling.conductance = feedback.conductance;
            cooling.contrastKelvin = potential - surface;
            cooling.crustalHeatFlux = feedback.crustalHeatFlux;
        }
        mantle::stepMantle(planet.mantle, cooling, feedback.slabCooling, previous, dtYears,
                           feedback.plateVelEast, feedback.plateVelNorth, spectralWs, workers);
    }
    double stepOutgassedMol = 0.0;
    const bool deferOutgas = wasWet && planet.state.magmaOceanClosed;
    {
        profile::ScopedTimer timer(prof ? &prof->heatPipesUs : nullptr);
        std::vector<magmatism::ProvinceEruptionPulse> eruptions;
        applyHeatPipeResult(planet, magmatism::stepHeatPipes(planetHeatPipesContext(planet), dtYears, workers, &eruptions),
                            deferOutgas ? &stepOutgassedMol : nullptr);
        for (const auto& pulse : eruptions) planet.events.recordOrMerge(pulse);
    }
    tectonics::LidHeat lidHeat{};
    {
        profile::ScopedTimer timer(prof ? &prof->planetHeatUs : nullptr);
        lidHeat = stepPlanetaryState(planet, dtYears, workers);
    }
    mantle::rescaleMantleStokesVelocity(planet.mantle, planet.state.mantlePotentialKelvin, planet.climate.surfaceKelvin);
    planet.time += dtYears;
    {
        std::vector<tectonics::MegathrustRupture> ruptures;
        auto tctx = planetTectonicsContext(planet);
        if (deferOutgas) tctx.slabCarbon.deferredOutgasMol = &stepOutgassedMol;
        tectonics::stepTectonics(tctx, dtYears, lidHeat, workers, tectonicsScratch, &ruptures);
        for (const auto& rupture : ruptures) planet.events.recordMegathrust(rupture);
    }
    // Measure once per geological commit. Live weather ticks only read the summary.
    double peakLidSpeedSquared = 0.0;
    double rmsLidSpeedSum = 0.0, lidAreaSum = 0.0;
    const auto& gridArea = planet.grid->area;
    for (size_t i = 0; i < planet.lid.solidLid.size(); ++i) {
        if (planet.lid.solidLid[i] > 0.0f) {
            const double v2 = dot(planet.lid.velocity[i], planet.lid.velocity[i]);
            peakLidSpeedSquared = std::max(peakLidSpeedSquared, v2);
            rmsLidSpeedSum += gridArea[i] * v2;
            lidAreaSum += gridArea[i];
        }
    }
    planet.lid.peakLidSpeedMPerYear = std::sqrt(peakLidSpeedSquared);
    planet.lid.rmsLidSpeedMPerYear = lidAreaSum > 0.0 ? std::sqrt(rmsLidSpeedSum / lidAreaSum) : 0.0;
    const bool hasMarineAfter = std::any_of(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(),
                                            [](double v) { return v > 0.0; });
    if (planet.ocean.surfaceWater > 0.0 && (!wasWet || (!hasMarineAfter && planet.ledger.oceanSaltKg > 0.0))) {
        // The first liquid (or an ocean re-condensing over abyssal evaporite salt beds)
        // establishes a marine identity before basin settling.
        for (size_t i = 0; i < planet.ocean.marineCellM3.size(); ++i)
            planet.ocean.marineCellM3[i] += std::exchange(planet.hydrology.freshwaterCellM3[i], 0.0);
    }
    const auto settleWater = [&](bool fastDrawdown) {
        profile::ScopedTimer timer(prof ? &prof->seaLevelUs : nullptr);
        if (prof) prof->seaLevelCalls.fetch_add(1, std::memory_order_relaxed);
        const ocean::FreshwaterStorage fresh{planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
                                             planet.hydrology.freshwaterVolume};
        const double running = planet.riverWater ? planet.riverWater->volumeM3 : 0.0;
        if (!planet.ocean.marineCellM3.empty()) {
            const ocean::StandingWaterInput waterIn{*planet.grid, planet.topography.elevation, planet.ocean,
                                                    fresh, running, planet.ledger.waterInventory};
            if (fastDrawdown && ocean::settleMarineDrawdownFast(waterIn, false)) return;
            ocean::settleStandingWater(waterIn, false, false, workers);
        } else {
            const std::span<const double> felsicSeeds = planet.crust.primordialMafic.empty()
                ? std::span<const double>(planet.crust.felsic) : std::span<const double>{};
            ocean::solveSeaLevel({*planet.grid, planet.topography.elevation, planet.ocean, fresh,
                                  running, planet.ledger.waterInventory, felsicSeeds}, false);
        }
    };
    equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
    {
        profile::ScopedTimer timer(prof ? &prof->climateUs : nullptr);
        { auto cctx = planetClimateContext(planet); weather::updateMeanRain(cctx, workers); }
    }
    tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers);
    const bool weathered = wasWet && planet.ocean.surfaceWater > 0.0;
    thread_local std::vector<tectonics::SurfaceExchange> stepRiverExchange;
    bool hasStepRiverExchange = false;
    bool postGeomChanged = false;
    if (weathered) {
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        bool hasDryOrFresh = planet.hydrology.freshwaterVolume > 0.0;
        if (!hasDryOrFresh) {
            for (size_t i = 0; i < planet.topography.elevation.size(); ++i) {
                const double head = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, i);
                if (head == ocean::DryWaterLevel || planet.topography.elevation[i] >= head) {
                    hasDryOrFresh = true;
                    break;
                }
            }
        }
        if (hasDryOrFresh) {
            const double priorEroded = planet.ledger.eroded;
            const double priorFresh = planet.hydrology.freshwaterVolume;
            const double priorSurf = planet.ocean.surfaceWater;
            stepRiverExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
            {
                profile::ScopedTimer timer(prof ? &prof->riversUs : nullptr);
                { auto hctx = planetHydrologyContext(planet); hydrology::erodeSurface(hctx, dtYears, stepRiverExchange); }
            }
            const bool hasFabric = planet.tectonics.fabric.cells.size() == stepRiverExchange.size();
            for (size_t i = 0; i < stepRiverExchange.size(); ++i) {
                double cutM3 = 0.0;
                for (size_t k = 0; k < 4; ++k) { planet.hydrology.landformExchange[i].removedM3[k] += stepRiverExchange[i].removedM3[k]; cutM3 += stepRiverExchange[i].removedM3[k]; }
                for (size_t k = 0; k < 2; ++k) planet.hydrology.landformExchange[i].depositedM3[k] += stepRiverExchange[i].depositedM3[k];
                if (hasFabric && cutM3 > 0.0) planet.tectonics.fabric.cells[i].cumulativeExhumationM += float(cutM3 / planet.grid->area[i]);
            }
            hasStepRiverExchange = true;
            {
                profile::ScopedTimer timer(prof ? &prof->coastsUs : nullptr);
                coast::erodeCoasts({*planet.grid, planet.topography.elevation, planet.ocean,
                                    {planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel,
                                     planet.hydrology.freshwaterVolume},
                                    planet.crust, planet.tectonics.damage, planet.climate.temperature,
                                    planet.climate.surfaceKelvin, planet.mantle.omega,
                                    planet.ledger.boundWater, planet.ledger.eroded, planet.ledger.deposited},
                                   dtYears, workers, planet.hydrology.landformExchange, planet.tectonics.fabric.cells);
            }
            aeolian::AeolianWindStep wind{};
            {
                profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
                wind = transportPlanetSand(planet, dtYears, true, workers, planet.hydrology.landformExchange);
            }
            const bool eroded = (planet.ledger.eroded != priorEroded) || wind.moved;
            if (eroded) {
                profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
                isostasy::updateElevation(planetElevationContext(planet), workers);
                postGeomChanged = true;
            }
            const double beforeHydration = planet.ocean.surfaceWater;
            {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planetCrustWaterContext(planet), dtYears, workers);
            }
            if (eroded || priorFresh > 0.0 || planet.hydrology.freshwaterVolume != priorFresh
                || planet.ocean.surfaceWater != priorSurf || planet.ocean.surfaceWater != beforeHydration) {
                equilibrateElevationAndWater(planet, prof, workers, true,
                                             !eroded && priorFresh == 0.0 && planet.hydrology.freshwaterVolume == 0.0,
                                             settleWater, true);
            }
        } else {
            std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
            std::fill(planet.hydrology.riverLevel.begin(), planet.hydrology.riverLevel.end(), ocean::DryWaterLevel);
            const double beforeHydration = planet.ocean.surfaceWater;
            {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planetCrustWaterContext(planet), dtYears, workers);
            }
            if (planet.ocean.surfaceWater != beforeHydration)
                equilibrateElevationAndWater(planet, prof, workers, true, true, settleWater, true);
        }
    } else {
        std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        aeolian::AeolianWindStep wind{};
        {
            profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
            wind = transportPlanetSand(planet, dtYears, false, workers, planet.hydrology.landformExchange);
        }
        if (wind.moved) {
            equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
            postGeomChanged = true;
        }
    }
    const double carbonDtYears = (weathered || planet.ocean.surfaceWater <= 0.0) ? dtYears : 0.0;
    {
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        auto cctx = planetCarbonContext(planet);
        carbon::stepCarbon(cctx, carbonDtYears, workers,
            hasStepRiverExchange ? std::span<const tectonics::SurfaceExchange>(stepRiverExchange) : std::span<const tectonics::SurfaceExchange>{},
            stepOutgassedMol);
    }
    // Erosion and chemistry for the elapsed interval precede its arrivals.
    bool impacted = false;
    {
        profile::ScopedTimer timer(prof ? &prof->impactsUs : nullptr);
        std::vector<impacts::ImpactShock> shocks;
        auto ictx = planetImpactContext(planet);
        impacted = impacts::stepPlanetaryImpacts(ictx, previous, planet.time, workers, &shocks);
        for (const auto& shock : shocks) planet.events.record(shock);
    }
    if (impacted) {
        equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
        postGeomChanged = true;
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        auto cctx = planetCarbonContext(planet); carbon::stepCarbon(cctx, 0.0, workers);
    }
    if (postGeomChanged) tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers);
    if (!planet.ocean.marineCellM3.empty() && (planet.ocean.surfaceWater > 0.0 || wasWet)) {
        profile::ScopedTimer timer(prof ? &prof->publishMarineUs : nullptr);
        ocean::publishMarineGeometry(*planet.grid, planet.ocean, false);
    }
    profile::ScopedTimer landTimer(prof ? &prof->landformUs : nullptr);
    auto lctx = planetAdvanceLandformContext(planet);
    geomorphology::advanceLandform(lctx, workers, dtYears, weathered);
}

} // namespace derivean::planet
