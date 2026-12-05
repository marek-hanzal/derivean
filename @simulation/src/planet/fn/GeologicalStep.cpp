#include "planet/fn/GeologicalStepInternal.hpp"
#include "planet/fn/SurfaceContext.hpp"

#include "carbon/fn/Carbon.hpp"
#include "channels/fn/RiverWater.hpp"
#include "geomorphology/fn/Landform.hpp"
#include "impacts/fn/Impacts.hpp"
#include "magmatism/fn/HeatPipes.hpp"
#include "mantle/fn/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "planet/fn/DeepEarthContext.hpp"
#include "planet/fn/PlanetEvolution.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "profile/fn/StageTrace.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

using detail::GeologyStepContext;
using detail::NodeIdx;
using detail::StepRunner;

struct ObserverStageBridge final : profile::StageTraceSink {
    ObserverStageBridge(const Planet* p, GeologyObserver* obs, double dt) noexcept : planet(p), observer(obs), dtYears(dt) {}
    const Planet* planet{nullptr};
    GeologyObserver* observer{nullptr};
    double dtYears{0.0};

    void onStageBegin(std::string_view stageId, std::string_view parentId, int substep) noexcept override {
        if (!observer || !planet) return;
        observer->beforeNode(*planet, {stageId, parentId, GeologyNodeKind::Process, true, true, 0, dtYears, substep});
    }
    void onStageEnd(std::string_view stageId, std::string_view parentId, uint64_t elapsedUs, int substep) noexcept override {
        if (!observer || !planet) return;
        observer->afterNode(*planet, {stageId, parentId, GeologyNodeKind::Process, true, true, elapsedUs, dtYears, substep});
    }
};

} // namespace

GeologicalStepAttempt runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                                        tectonics::TectonicsScratch* tectonicsScratch,
                                        spectral::SpectralWorkspace* spectralWs,
                                        MantleFeedbackScratch& feedback,
                                        GeologyFaultKind fault,
                                        const CompiledGeologyPipeline* pipelinePtr,
                                        GeologyObserver* observer) {
    if (pipelinePtr && (!pipelinePtr->valid || !pipelinePtr->canonical)) {
        return {false, GeologyFailureReason::NonFiniteState};
    }
    const CompiledGeologyPipeline& plan = pipelinePtr ? *pipelinePtr : defaultGeologyPipeline();
    assert(detail::verifyNodeIdxAlignment(plan));
    GeologicalStepAttempt attempt{};
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->steps.fetch_add(1, std::memory_order_relaxed);

    ObserverStageBridge stageBridge{&planet, observer, dtYears};
    profile::ScopedStageTraceSink stageGuard(observer ? &stageBridge : nullptr);
    const StepRunner runner{planet, dtYears, workers, prof, plan, observer, attempt};
    const auto settleWater = [&](bool fastDrawdown) { runner.settleWater(fastDrawdown); };

    GeologyStepContext ctx{};
    runner.run(NodeIdx::RiversDrain, true, [&] {
        auto rctx = planetRiverWaterContext(planet);
        channels::drainRivers(rctx);
    });
    ctx.previous = planet.time;
    ctx.wasWet = planet.ocean.surfaceWater > 0.0;
    ctx.potential = planet.state.mantlePotentialKelvin;
    ctx.surface = planet.climate.surfaceKelvin;
    ctx.deferOutgas = ctx.wasWet && planet.state.magmaOceanClosed;

    runner.run(NodeIdx::MantleStep, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->mantleUs : nullptr);
        tectonics::projectTectonicFeedbackToMantle(
            planetMantleFeedbackInput(planet), mantle::mantleBoundaryDepth(ctx.potential, ctx.surface, mobileLidShareFor(planet)),
            feedback.conductance, feedback.slabCooling, &feedback.plateVelEast, &feedback.plateVelNorth,
            &feedback.crustalHeatFlux, workers);
        mantle::MantleLidCooling cooling{{}, 0.0, ctx.potential, ctx.surface, planet.state.magmaOceanClosed, {}};
        if (planet.state.magmaOceanClosed) {
            cooling.conductance = feedback.conductance;
            cooling.contrastKelvin = ctx.potential - ctx.surface;
            cooling.crustalHeatFlux = feedback.crustalHeatFlux;
        }
        mantle::stepMantle(planet.mantle, cooling, feedback.slabCooling, ctx.previous, dtYears,
                           feedback.plateVelEast, feedback.plateVelNorth, spectralWs, workers);
    });
    runner.run(NodeIdx::HeatPipes, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->heatPipesUs : nullptr);
        std::vector<magmatism::ProvinceEruptionPulse> eruptions;
        applyHeatPipeResult(planet, magmatism::stepHeatPipes(planetHeatPipesContext(planet), dtYears, workers, &eruptions),
                            ctx.deferOutgas ? &ctx.stepOutgassedMol : nullptr);
        for (const auto& pulse : eruptions) planet.events.recordOrMerge(pulse);
    });
    ctx.wasSnowball = planet.state.snowballActive;
    runner.run(NodeIdx::PlanetaryState, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->planetHeatUs : nullptr);
        ctx.lidHeat = stepPlanetaryState(planet, dtYears, workers);
    });
    ctx.snowballTerminated = ctx.wasSnowball && !planet.state.snowballActive
                          && planet.state.magmaOceanClosed && planet.ocean.surfaceWater > 0.0;
    if (fault == GeologyFaultKind::GlaciologyNonConvergent) planet.ice.lastSolveConverged = false;
    if (!planet.ice.lastSolveConverged) return {false, GeologyFailureReason::GlaciologyDidNotConverge};

    runner.run(NodeIdx::RescaleStokes, true, [&] {
        mantle::rescaleMantleStokesVelocity(planet.mantle, planet.state.mantlePotentialKelvin, planet.climate.surfaceKelvin);
    });
    runner.run(NodeIdx::ClockAdvance, true, [&] { planet.time += dtYears; });
    runner.run(NodeIdx::TectonicsStep, true, [&] {
        std::vector<tectonics::MegathrustRupture> ruptures;
        auto tctx = planetTectonicsContext(planet);
        if (ctx.deferOutgas) tctx.slabCarbon.deferredOutgasMol = &ctx.stepOutgassedMol;
        tectonics::TectonicsStepStatus tec = tectonics::stepTectonics(
            tctx, dtYears, ctx.lidHeat, workers, tectonicsScratch, &ruptures);
        if (fault == GeologyFaultKind::RheologyNonConvergent) { tec.ok = false; tec.rheologyConverged = false; tec.rheologyForceError = 2.5; }
        else if (fault == GeologyFaultKind::CrustCflExhausted) { tec.ok = false; tec.cflExhausted = true; }
        attempt.rheologyForceError = tec.rheologyForceError;
        if (!tec.ok) {
            attempt.ok = false;
            attempt.reason = tec.nonFinite ? GeologyFailureReason::NonFiniteState
                : (tec.cflExhausted ? GeologyFailureReason::CrustCflExhausted : GeologyFailureReason::RheologyDidNotConverge);
            return;
        }
        for (const auto& rupture : ruptures) planet.events.recordMegathrust(rupture);
    });
    if (!attempt.ok) return attempt;

    runner.run(NodeIdx::MeasureLid, true, [&] { measureLidSpeedSummary(planet); });
    runner.run(NodeIdx::PromoteMarine, true, [&] {
        const bool hasMarineAfter = std::any_of(planet.ocean.marineCellM3.begin(), planet.ocean.marineCellM3.end(),
                                                [](double v) { return v > 0.0; });
        if (planet.ocean.surfaceWater > 0.0 && (!ctx.wasWet || (!hasMarineAfter && planet.ledger.oceanSaltKg > 0.0)))
            for (size_t i = 0; i < planet.ocean.marineCellM3.size(); ++i)
                planet.ocean.marineCellM3[i] += std::exchange(planet.hydrology.freshwaterCellM3[i], 0.0);
    });
    runner.run(NodeIdx::EquilibratePostTectonics, true, [&] {
        isostasy::FlexureSolveStatus flex0 = equilibrateElevationAndWater(
            planet, prof, workers, planet.ocean.surfaceWater > 0.0 || ctx.wasWet, false, settleWater);
        if (fault == GeologyFaultKind::FlexureNonConvergent) { flex0.converged = false; flex0.relativeResidual = 1.0; }
        runner.checkFlex(flex0);
    });
    if (!attempt.ok) return attempt;
    runner.run(NodeIdx::MeanRain, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->climateUs : nullptr);
        auto cctx = planetClimateContext(planet);
        weather::updateMeanRain(cctx, workers);
    });
    runner.run(NodeIdx::GeothermPre, true, [&] { tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers); });

    ctx.weathered = ctx.wasWet && planet.ocean.surfaceWater > 0.0;
    thread_local std::vector<tectonics::SurfaceExchange> stepRiverExchange, stepWindExchange;
    detail::runGeologicalSurfacePhase(runner, ctx, stepRiverExchange, stepWindExchange);
    if (!attempt.ok) return attempt;

    const double carbonDtYears = (ctx.weathered || planet.ocean.surfaceWater <= 0.0) ? dtYears : 0.0;
    runner.run(NodeIdx::CarbonStep, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        auto cctx = planetCarbonContext(planet);
        const auto riverSpan = ctx.hasStepRiverExchange
            ? std::span<const tectonics::SurfaceExchange>(stepRiverExchange)
            : std::span<const tectonics::SurfaceExchange>{};
        carbon::stepCarbon(cctx, carbonDtYears, workers, riverSpan, ctx.stepOutgassedMol,
                           planet.ice.thicknessM, ctx.snowballTerminated, &ctx.capCarbMol);
    });
    runner.run(NodeIdx::SnowballCap, ctx.snowballTerminated && ctx.capCarbMol > 0.0, [&] {
        depositSnowballCapCarbonatePulse(planet, ctx.capCarbMol);
    });
    runner.run(NodeIdx::ImpactsStep, true, [&] {
        profile::ScopedTimer timer(prof ? &prof->impactsUs : nullptr);
        std::vector<impacts::ImpactShock> shocks;
        auto ictx = planetImpactContext(planet);
        ctx.impacted = impacts::stepPlanetaryImpacts(ictx, ctx.previous, planet.time, workers, &shocks);
        for (const auto& shock : shocks) planet.events.record(shock);
    });
    runner.run(NodeIdx::EquilibratePostImpact, ctx.impacted, [&] {
        if (runner.checkFlex(equilibrateElevationAndWater(
                planet, prof, workers, planet.ocean.surfaceWater > 0.0 || ctx.wasWet, false, settleWater)))
            ctx.postGeomChanged = true;
    });
    if (!attempt.ok) return attempt;
    runner.run(NodeIdx::CarbonPostImpact, ctx.impacted, [&] {
        profile::ScopedTimer timer(prof ? &prof->carbonUs : nullptr);
        auto cctx = planetCarbonContext(planet);
        carbon::stepCarbon(cctx, 0.0, workers);
    });
    runner.run(NodeIdx::GeothermPost, ctx.postGeomChanged, [&] {
        tectonics::updateCrustGeotherm(planetCrustGeothermInput(planet), workers);
    });
    runner.run(NodeIdx::PublishMarine, !planet.ocean.marineCellM3.empty() && (planet.ocean.surfaceWater > 0.0 || ctx.wasWet), [&] {
        profile::ScopedTimer timer(prof ? &prof->publishMarineUs : nullptr);
        ocean::publishMarineGeometry(*planet.grid, planet.ocean, false);
    });
    runner.run(NodeIdx::AdvanceLandform, true, [&] {
        profile::ScopedTimer landTimer(prof ? &prof->landformUs : nullptr);
        auto lctx = planetAdvanceLandformContext(planet);
        geomorphology::advanceLandform(lctx, workers, dtYears, ctx.weathered);
    });
    if (fault == GeologyFaultKind::NonFiniteElevation && !planet.topography.elevation.empty())
        planet.topography.elevation[0] = std::numeric_limits<float>::quiet_NaN();
    return attempt;
}

} // namespace derivean::planet
