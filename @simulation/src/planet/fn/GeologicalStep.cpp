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
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <span>
#include <utility>
#include <vector>

namespace derivean::planet {
namespace {

using detail::NodeBinding;
using detail::ObserverStageBridge;
using detail::StepExec;
using detail::alwaysRun;

void execRiversDrain(StepExec& e) {
    auto rctx = planetRiverWaterContext(e.planet);
    channels::drainRivers(rctx);
    e.ctx.previous = e.planet.time;
    e.ctx.wasWet = e.planet.ocean.surfaceWater > 0.0;
    e.ctx.potential = e.planet.state.mantlePotentialKelvin;
    e.ctx.surface = e.planet.climate.surfaceKelvin;
    e.ctx.deferOutgas = e.ctx.wasWet && e.planet.state.magmaOceanClosed;
}

void execMantleStep(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->mantleUs : nullptr);
    tectonics::projectTectonicFeedbackToMantle(
        planetMantleFeedbackInput(e.planet), mantle::mantleBoundaryDepth(e.ctx.potential, e.ctx.surface, mobileLidShareFor(e.planet)),
        e.feedback.conductance, e.feedback.slabCooling, &e.feedback.plateVelEast, &e.feedback.plateVelNorth,
        &e.feedback.crustalHeatFlux, e.workers);
    mantle::MantleLidCooling cooling{{}, 0.0, e.ctx.potential, e.ctx.surface, e.planet.state.magmaOceanClosed, {}};
    if (e.planet.state.magmaOceanClosed) {
        cooling.conductance = e.feedback.conductance;
        cooling.contrastKelvin = e.ctx.potential - e.ctx.surface;
        cooling.crustalHeatFlux = e.feedback.crustalHeatFlux;
    }
    mantle::stepMantle(e.planet.mantle, cooling, e.feedback.slabCooling, e.ctx.previous, e.dtYears,
                       e.feedback.plateVelEast, e.feedback.plateVelNorth, e.spectralWs, e.workers);
}

void execHeatPipes(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->heatPipesUs : nullptr);
    std::vector<magmatism::ProvinceEruptionPulse> eruptions;
    applyHeatPipeResult(e.planet, magmatism::stepHeatPipes(planetHeatPipesContext(e.planet), e.dtYears, e.workers, &eruptions),
                        e.ctx.deferOutgas ? &e.ctx.stepOutgassedMol : nullptr);
    for (const auto& pulse : eruptions) e.planet.events.recordOrMerge(pulse);
}

void execPlanetaryState(StepExec& e) {
    e.ctx.wasSnowball = e.planet.state.snowballActive;
    { profile::ScopedTimer timer(e.prof ? &e.prof->planetHeatUs : nullptr); e.ctx.lidHeat = stepPlanetaryState(e.planet, e.dtYears, e.workers); }
    e.ctx.snowballTerminated = e.ctx.wasSnowball && !e.planet.state.snowballActive && e.planet.state.magmaOceanClosed && e.planet.ocean.surfaceWater > 0.0;
    if (e.fault == GeologyFaultKind::GlaciologyNonConvergent) e.planet.ice.lastSolveConverged = false;
    if (!e.planet.ice.lastSolveConverged) { e.attempt.ok = false; e.attempt.reason = GeologyFailureReason::GlaciologyDidNotConverge; }
}

void execRescaleStokes(StepExec& e) {
    mantle::rescaleMantleStokesVelocity(e.planet.mantle, e.planet.state.mantlePotentialKelvin, e.planet.climate.surfaceKelvin);
}

void execClockAdvance(StepExec& e) { e.planet.time += e.dtYears; }

void execTectonicsStep(StepExec& e) {
    std::vector<tectonics::MegathrustRupture> ruptures;
    auto tctx = planetTectonicsContext(e.planet);
    if (e.ctx.deferOutgas) tctx.slabCarbon.deferredOutgasMol = &e.ctx.stepOutgassedMol;
    tectonics::TectonicsStepStatus tec = tectonics::stepTectonics(tctx, e.dtYears, e.ctx.lidHeat, e.workers, e.tectonicsScratch, &ruptures);
    if (e.fault == GeologyFaultKind::RheologyNonConvergent) { tec.ok = false; tec.rheologyConverged = false; tec.rheologyForceError = 2.5; }
    else if (e.fault == GeologyFaultKind::CrustCflExhausted) { tec.ok = false; tec.cflExhausted = true; }
    e.attempt.rheologyForceError = tec.rheologyForceError;
    e.attempt.crustSubsteps = tec.crustSubsteps;
    if (!tec.ok) {
        e.attempt.ok = false;
        e.attempt.reason = tec.nonFinite ? GeologyFailureReason::NonFiniteState
            : (tec.cflExhausted ? GeologyFailureReason::CrustCflExhausted : GeologyFailureReason::RheologyDidNotConverge);
        return;
    }
    for (const auto& rupture : ruptures) e.planet.events.recordMegathrust(rupture);
}

void execMeasureLid(StepExec& e) { measureLidSpeedSummary(e.planet); }

void execPromoteMarine(StepExec& e) {
    const bool hasMarineAfter = std::any_of(e.planet.ocean.marineCellM3.begin(), e.planet.ocean.marineCellM3.end(), [](double v) { return v > 0.0; });
    if (e.planet.ocean.surfaceWater > 0.0 && (!e.ctx.wasWet || (!hasMarineAfter && e.planet.ledger.oceanSaltKg > 0.0)))
        for (size_t i = 0; i < e.planet.ocean.marineCellM3.size(); ++i)
            e.planet.ocean.marineCellM3[i] += std::exchange(e.planet.hydrology.freshwaterCellM3[i], 0.0);
}

void execEquilibratePostTectonics(StepExec& e) {
    const auto settleWater = [&](bool fast) { e.settleWater(fast); };
    isostasy::FlexureSolveStatus flex0 = equilibrateElevationAndWater(
        e.planet, e.prof, e.workers, e.planet.ocean.surfaceWater > 0.0 || e.ctx.wasWet, false, settleWater);
    if (e.fault == GeologyFaultKind::FlexureNonConvergent) { flex0.converged = false; flex0.relativeResidual = 1.0; }
    e.checkFlex(flex0);
}

void execMeanRain(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->climateUs : nullptr);
    auto cctx = planetClimateContext(e.planet);
    weather::updateMeanRain(cctx, e.workers);
}

void execGeothermPre(StepExec& e) {
    tectonics::updateCrustGeotherm(planetCrustGeothermInput(e.planet), e.workers);
    e.ctx.weathered = e.ctx.wasWet && e.planet.ocean.surfaceWater > 0.0;
    if (e.ctx.weathered) {
        e.planet.hydrology.landformExchange.resize(size_t(e.planet.grid->cells));
        e.ctx.hasDryOrFresh = e.planet.hydrology.freshwaterVolume > 0.0;
        for (size_t i = 0; !e.ctx.hasDryOrFresh && i < e.planet.topography.elevation.size(); ++i) {
            const double head = ocean::marineLevelAt(e.planet.ocean, e.planet.topography.elevation, i);
            if (head == ocean::DryWaterLevel || e.planet.topography.elevation[i] >= head) e.ctx.hasDryOrFresh = true;
        }
        e.ctx.priorEroded = e.planet.ledger.eroded;
        e.ctx.priorFresh = e.planet.hydrology.freshwaterVolume;
        e.ctx.priorSurf = e.planet.ocean.surfaceWater;
        e.ctx.beforeHydration = e.planet.ocean.surfaceWater;
    }
}

void execCarbonStep(StepExec& e) {
    const double carbonDtYears = (e.ctx.weathered || e.planet.ocean.surfaceWater <= 0.0) ? e.dtYears : 0.0;
    profile::ScopedTimer timer(e.prof ? &e.prof->carbonUs : nullptr);
    auto cctx = planetCarbonContext(e.planet);
    const auto riverSpan = e.ctx.hasStepRiverExchange ? std::span<const tectonics::SurfaceExchange>(e.stepRiverExchange) : std::span<const tectonics::SurfaceExchange>{};
    carbon::stepCarbon(cctx, carbonDtYears, e.workers, riverSpan, e.ctx.stepOutgassedMol,
                       e.planet.ice.thicknessM, e.ctx.snowballTerminated, &e.ctx.capCarbMol);
}

bool predSnowballCap(const StepExec& e) noexcept { return e.ctx.snowballTerminated && e.ctx.capCarbMol > 0.0; }
void execSnowballCap(StepExec& e) { depositSnowballCapCarbonatePulse(e.planet, e.ctx.capCarbMol); }
// Re-equilibrate elevation/water after shelf sediment transfer (Beaumont 1981, credits/planet.md) or impact.
void execEquilibratePostSurfaceEvent(StepExec& e) {
    const auto settleWater = [&](bool fast) { e.settleWater(fast); };
    if (e.checkFlex(equilibrateElevationAndWater(e.planet, e.prof, e.workers, e.planet.ocean.surfaceWater > 0.0 || e.ctx.wasWet, false, settleWater)))
        e.ctx.postGeomChanged = true;
}

void execImpactsStep(StepExec& e) {
    profile::ScopedTimer timer(e.prof ? &e.prof->impactsUs : nullptr);
    std::vector<impacts::ImpactShock> shocks;
    auto ictx = planetImpactContext(e.planet);
    e.ctx.impacted = impacts::stepPlanetaryImpacts(ictx, e.ctx.previous, e.planet.time, e.workers, &shocks);
    for (const auto& shock : shocks) e.planet.events.record(shock);
}

bool predImpacted(const StepExec& e) noexcept { return e.ctx.impacted; }
void execCarbonPostImpact(StepExec& e) { profile::ScopedTimer t(e.prof ? &e.prof->carbonUs : nullptr); auto c = planetCarbonContext(e.planet); carbon::stepCarbon(c, 0.0, e.workers); }
bool predGeothermPost(const StepExec& e) noexcept { return e.ctx.postGeomChanged; }
void execGeothermPost(StepExec& e) { tectonics::updateCrustGeotherm(planetCrustGeothermInput(e.planet), e.workers); }
bool predPublishMarine(const StepExec& e) noexcept { return !e.planet.ocean.marineCellM3.empty() && (e.planet.ocean.surfaceWater > 0.0 || e.ctx.wasWet); }
void execPublishMarine(StepExec& e) { profile::ScopedTimer t(e.prof ? &e.prof->publishMarineUs : nullptr); ocean::publishMarineGeometry(*e.planet.grid, e.planet.ocean, false); }
void execAdvanceLandform(StepExec& e) { profile::ScopedTimer t(e.prof ? &e.prof->landformUs : nullptr); auto l = planetAdvanceLandformContext(e.planet); geomorphology::advanceLandform(l, e.workers, e.dtYears, e.ctx.weathered); }

constexpr std::array<NodeBinding, 34> NodeBindings{{
    {"rivers.drain", alwaysRun, execRiversDrain}, {"mantle.step", alwaysRun, execMantleStep},
    {"magmatism.heatPipes", alwaysRun, execHeatPipes}, {"state.planetary", alwaysRun, execPlanetaryState},
    {"mantle.rescaleStokes", alwaysRun, execRescaleStokes}, {"clock.advance", alwaysRun, execClockAdvance},
    {"tectonics.step", alwaysRun, execTectonicsStep}, {"tectonics.measureLid", alwaysRun, execMeasureLid},
    {"ocean.promoteMarine", alwaysRun, execPromoteMarine}, {"equilibrate.postTectonics", alwaysRun, execEquilibratePostTectonics},
    {"climate.meanRain", alwaysRun, execMeanRain}, {"tectonics.geothermPre", alwaysRun, execGeothermPre},
    {"hydrology.erodeSurface", detail::predWetLand, detail::execErodeSurface}, {"coast.erodeCoasts", detail::predWetLand, detail::execErodeCoasts},
    {"aeolian.transportWet", detail::predWetLand, detail::execAeolianWet}, {"isostasy.postErosion", detail::predWetLandEroded, detail::execIsostasyPostErosion},
    {"tectonics.crustWaterWet", detail::predWetLand, detail::execCrustWaterWet}, {"equilibrate.postErosion", detail::predWetLandEquil, detail::execEquilibratePostErosion},
    {"hydrology.clearDryRivers", detail::predWetOcean, detail::execClearDryRivers}, {"tectonics.crustWaterOcean", detail::predWetOcean, detail::execCrustWaterOcean},
    {"equilibrate.postOceanHydration", detail::predWetOceanEquil, detail::execEquilibratePostOceanHydration}, {"climate.dryDatum", detail::predDry, detail::execDryDatum},
    {"aeolian.transportDry", detail::predDry, detail::execAeolianDry}, {"equilibrate.postDryAeolian", detail::predDryEquil, detail::execEquilibratePostDryAeolian},
    {"carbon.step", alwaysRun, execCarbonStep}, {"carbon.snowballCap", predSnowballCap, execSnowballCap},
    {"equilibrate.postSnowballCap", predSnowballCap, execEquilibratePostSurfaceEvent},
    {"impacts.step", alwaysRun, execImpactsStep}, {"equilibrate.postImpact", predImpacted, execEquilibratePostSurfaceEvent},
    {"carbon.postImpact", predImpacted, execCarbonPostImpact}, {"tectonics.geothermPost", predGeothermPost, execGeothermPost},
    {"ocean.publishMarine", predPublishMarine, execPublishMarine}, {"ocean.depositBlackShale", detail::predDepositBlackShale, detail::execDepositBlackShale},
    {"landform.advance", alwaysRun, execAdvanceLandform},
}};

} // namespace

GeologicalStepAttempt runGeologicalStep(Planet& planet, double dtYears, core::Workers* workers,
                                        tectonics::TectonicsScratch* tectonicsScratch, spectral::SpectralWorkspace* spectralWs,
                                        MantleFeedbackScratch& feedback, GeologyFaultKind fault,
                                        const CompiledGeologyPipeline* pipelinePtr, GeologyObserver* observer) {
    if (pipelinePtr && (!pipelinePtr->valid || !pipelinePtr->canonical)) return {false, GeologyFailureReason::NonFiniteState};
    const CompiledGeologyPipeline& plan = pipelinePtr ? *pipelinePtr : defaultGeologyPipeline();
    if (plan.nodes.size() != NodeBindings.size()) return {false, GeologyFailureReason::NonFiniteState};
    for (size_t i = 0; i < NodeBindings.size(); ++i)
        if (plan.nodes[i].id != NodeBindings[i].id) return {false, GeologyFailureReason::NonFiniteState};
    GeologicalStepAttempt attempt{};
    profile::StepProfile* prof = profile::activeProfile();
    if (prof) prof->steps.fetch_add(1, std::memory_order_relaxed);
    ObserverStageBridge stageBridge{&planet, observer, dtYears};
    profile::ScopedStageTraceSink stageGuard(observer ? &stageBridge : nullptr);
    thread_local std::vector<tectonics::SurfaceExchange> stepRiverExchange, stepWindExchange;
    StepExec exec{planet, dtYears, workers, tectonicsScratch, spectralWs, feedback, fault, prof, plan, observer, attempt, {}, stepRiverExchange, stepWindExchange};

    for (size_t i = 0; i < plan.nodes.size(); ++i) {
        const bool active = i < plan.enabled.size() && plan.enabled[i] != 0 && NodeBindings[i].shouldRun(exec);
        if (!observer) {
            if (active) NodeBindings[i].execute(exec);
        } else {
            const GeologyNodeSpec& spec = plan.nodes[i];
            GeologyNodeEvent ev{spec.id, spec.parent, spec.kind, false, active, 0, dtYears, -1, nullptr};
            observer->beforeNode(planet, ev);
            const auto t0 = std::chrono::steady_clock::now();
            struct Guard {
                GeologyObserver* obs; const Planet& p; GeologyNodeEvent& e; std::chrono::steady_clock::time_point s; bool timed;
                ~Guard() {
                    if (timed) e.elapsedUs = uint64_t(std::max<int64_t>(0, std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::steady_clock::now() - s).count()));
                    obs->afterNode(p, e);
                }
            } guard{observer, planet, ev, t0, active};
            if (active) NodeBindings[i].execute(exec);
        }
        if (!attempt.ok) return attempt;
    }
    if (fault == GeologyFaultKind::NonFiniteElevation && !planet.topography.elevation.empty())
        planet.topography.elevation[0] = std::numeric_limits<float>::quiet_NaN();
    return attempt;
}

} // namespace derivean::planet
