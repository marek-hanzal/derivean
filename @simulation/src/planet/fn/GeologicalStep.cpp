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
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::planet {

GeologicalStepAttempt runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                                        tectonics::TectonicsScratch* tectonicsScratch,
                                        spectral::SpectralWorkspace* spectralWs,
                                        MantleFeedbackScratch& feedback,
                                        GeologyFaultKind fault) {
    GeologicalStepAttempt attempt{};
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
    const bool wasSnowball = planet.state.snowballActive;
    tectonics::LidHeat lidHeat{};
    { profile::ScopedTimer timer(prof ? &prof->planetHeatUs : nullptr); lidHeat = stepPlanetaryState(planet, dtYears, workers); }
    const bool snowballTerminated = wasSnowball && !planet.state.snowballActive && planet.state.magmaOceanClosed && planet.ocean.surfaceWater > 0.0;
    if (fault == GeologyFaultKind::GlaciologyNonConvergent) planet.ice.lastSolveConverged = false;
    if (!planet.ice.lastSolveConverged) return {false, GeologyFailureReason::GlaciologyDidNotConverge};
    mantle::rescaleMantleStokesVelocity(planet.mantle, planet.state.mantlePotentialKelvin, planet.climate.surfaceKelvin);
    planet.time += dtYears;
    {
        std::vector<tectonics::MegathrustRupture> ruptures;
        auto tctx = planetTectonicsContext(planet);
        if (deferOutgas) tctx.slabCarbon.deferredOutgasMol = &stepOutgassedMol;
        tectonics::TectonicsStepStatus tec = tectonics::stepTectonics(tctx, dtYears, lidHeat, workers, tectonicsScratch, &ruptures);
        if (fault == GeologyFaultKind::RheologyNonConvergent) {
            tec.ok = false; tec.rheologyConverged = false; tec.rheologyForceError = 2.5;
        } else if (fault == GeologyFaultKind::CrustCflExhausted) {
            tec.ok = false; tec.cflExhausted = true;
        }
        attempt.rheologyForceError = tec.rheologyForceError;
        if (!tec.ok) {
            attempt.ok = false;
            attempt.reason = tec.nonFinite ? GeologyFailureReason::NonFiniteState
                : (tec.cflExhausted ? GeologyFailureReason::CrustCflExhausted : GeologyFailureReason::RheologyDidNotConverge);
            return attempt;
        }
        for (const auto& rupture : ruptures) planet.events.recordMegathrust(rupture);
    }
    measureLidSpeedSummary(planet);
    const bool hasMarineAfter = std::any_of(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(),
                                            [](double v) { return v > 0.0; });
    if (planet.ocean.surfaceWater > 0.0 && (!wasWet || (!hasMarineAfter && planet.ledger.oceanSaltKg > 0.0))) {
        for (size_t i = 0; i < planet.ocean.marineCellM3.size(); ++i)
            planet.ocean.marineCellM3[i] += std::exchange(planet.hydrology.freshwaterCellM3[i], 0.0);
    }
    const auto settleWater = [&](bool fastDrawdown) {
        settlePlanetStandingWater(planet, prof, workers, fastDrawdown);
    };
    const auto checkFlex = [&](const isostasy::FlexureSolveStatus& st) -> bool {
        if (!std::isfinite(st.relativeResidual) || st.relativeResidual > attempt.flexureResidual)
            attempt.flexureResidual = st.relativeResidual;
        if (!st.converged) {
            attempt.ok = false; attempt.reason = GeologyFailureReason::FlexureDidNotConverge;
            return false;
        }
        return true;
    };
    isostasy::FlexureSolveStatus flex0 = equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater);
    if (fault == GeologyFaultKind::FlexureNonConvergent) { flex0.converged = false; flex0.relativeResidual = 1.0; }
    if (!checkFlex(flex0)) return attempt;
    {
        profile::ScopedTimer timer(prof ? &prof->climateUs : nullptr);
        { auto cctx = planetClimateContext(planet); weather::updateMeanRain(cctx, workers); }
    }
    tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers);
    const bool weathered = wasWet && planet.ocean.surfaceWater > 0.0;
    thread_local std::vector<tectonics::SurfaceExchange> stepRiverExchange, stepWindExchange;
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
            applySurfaceStratigraphyStep(planet, stepRiverExchange, dtYears, StratigraphicProducer::Fluvial);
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
                stepWindExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
                auto actx = planetAeolianContext(planet);
                wind = aeolian::transportSand(actx, dtYears, true, workers, stepWindExchange, planet.tectonics.fabric.cells);
                if (wind.moved) applySurfaceStratigraphyStep(planet, stepWindExchange, dtYears, StratigraphicProducer::Aeolian);
            }
            const bool eroded = (planet.ledger.eroded != priorEroded) || wind.moved;
            if (eroded) {
                profile::ScopedTimer timer(prof ? &prof->elevationUs : nullptr);
                if (!checkFlex(isostasy::updateElevation(planetElevationContext(planet), workers))) return attempt;
                postGeomChanged = true;
            }
            const double beforeHydration = planet.ocean.surfaceWater;
            {
                profile::ScopedTimer timer(prof ? &prof->crustWaterUs : nullptr);
                tectonics::stepCrustWater(planetCrustWaterContext(planet), dtYears, workers);
            }
            if (eroded || priorFresh > 0.0 || planet.hydrology.freshwaterVolume != priorFresh
                || planet.ocean.surfaceWater != priorSurf || planet.ocean.surfaceWater != beforeHydration) {
                if (!checkFlex(equilibrateElevationAndWater(planet, prof, workers, true,
                               !eroded && priorFresh == 0.0 && planet.hydrology.freshwaterVolume == 0.0,
                               settleWater, true))) return attempt;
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
                if (!checkFlex(equilibrateElevationAndWater(planet, prof, workers, true, true, settleWater, true))) return attempt;
        }
    } else {
        std::fill(planet.hydrology.riverDischarge.begin(), planet.hydrology.riverDischarge.end(), 0.0f);
        planet.hydrology.landformExchange.resize(size_t(planet.grid->cells));
        aeolian::AeolianWindStep wind{};
        {
            profile::ScopedTimer timer(prof ? &prof->windUs : nullptr);
            stepWindExchange.assign(size_t(planet.grid->cells), tectonics::SurfaceExchange{});
            { auto cctx = planetClimateContext(planet); weather::updateAtmosphericDatum(cctx, workers); }
            auto actx = planetAeolianContext(planet);
            wind = aeolian::transportSand(actx, dtYears, false, workers, stepWindExchange, planet.tectonics.fabric.cells);
            if (wind.moved) applySurfaceStratigraphyStep(planet, stepWindExchange, dtYears, StratigraphicProducer::Aeolian);
        }
        if (wind.moved) {
            if (!checkFlex(equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater))) return attempt;
            postGeomChanged = true;
        }
    }
    const double carbonDtYears = (weathered || planet.ocean.surfaceWater <= 0.0) ? dtYears : 0.0;
    double capCarbMol = 0.0;
    {
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        auto cctx = planetCarbonContext(planet);
        const auto riverSpan = hasStepRiverExchange ? std::span<const tectonics::SurfaceExchange>(stepRiverExchange) : std::span<const tectonics::SurfaceExchange>{};
        carbon::stepCarbon(cctx, carbonDtYears, workers, riverSpan, stepOutgassedMol, planet.ice.thicknessM, snowballTerminated, &capCarbMol);
    }
    if (snowballTerminated && capCarbMol > 0.0) depositSnowballCapCarbonatePulse(planet, capCarbMol);
    bool impacted = false;
    {
        profile::ScopedTimer timer(prof ? &prof->impactsUs : nullptr);
        std::vector<impacts::ImpactShock> shocks;
        auto ictx = planetImpactContext(planet);
        impacted = impacts::stepPlanetaryImpacts(ictx, previous, planet.time, workers, &shocks);
        for (const auto& shock : shocks) planet.events.record(shock);
    }
    if (impacted) {
        if (!checkFlex(equilibrateElevationAndWater(planet, prof, workers, planet.ocean.surfaceWater > 0.0 || wasWet, false, settleWater))) return attempt;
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
    if (fault == GeologyFaultKind::NonFiniteElevation && !planet.topography.elevation.empty())
        planet.topography.elevation[0] = std::numeric_limits<float>::quiet_NaN();
    return attempt;
}

} // namespace derivean::planet
