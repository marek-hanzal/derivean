#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "post-impact-covered-melt/fn/ControlPostImpactCoveredMeltFlow.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>
#include <utility>

namespace derivean::application {

namespace {

using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::postImpact::surfaceRadiusMeters;
constexpr double liveClockRefreshSeconds = 0.25;

} // namespace

void requestPlanetCooling(PlanetSurfaceSessionState& session, const SimulationClock& clock) {
    session.requestedClock = clock;
    session.computing = true;
    session.failed = false;
    if (!isPlanetGenerationComplete(session.confirmedClock)) {
        session.activeGenerationStepStart = std::chrono::steady_clock::now();
    }
    session.coolingWorker->request({
        clock,
        session.activeImpactSeed,
        session.meltCoolingPlan,
        true,
        simulation::sphere::standardPlanetarySubdivisionLevel,
        session.worldRunIdentifier,
    });
}

const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds) {
    if (session.computing || session.advancing) {
        return "A step is already computing. Poll game_get_state.";
    }
    if (isPlanetGenerationComplete(session.confirmedClock) && durationSeconds > maximumLiveAdvanceSeconds) {
        return "Live fast-forward is limited to one Julian year per request.";
    }
    const auto next = planPlanetAdvance(session.confirmedClock, durationSeconds);
    if (!next) {
        return "This duration is too small to advance the current clock.";
    }
    session.runningClock = false;
    session.targetClock = *next;
    session.advancing = true;
    requestPlanetCooling(session, nextPlanetAdvancePublication(session.confirmedClock, session.targetClock));
    return nullptr;
}

void startPlayerGenerationSession(PlanetSurfaceSessionState& session) {
    preparePlayerGenerationGlobe(session.window, session.viewport, *session.inspector, session.navigation,
                                 session.controls, *session.teleport, session.explorer, session.astronomy.moon,
                                 planetSurfaceRadiusMeters, session.hasLanded);
    static_cast<void>(requestPlanetAdvance(session, planetGenerationEnd.epochSeconds));
}

void resetPlanetToOrigin(PlanetSurfaceSessionState& session, bool refreshPlanet) {
    session.coolingWorker->discardPending();
    session.teleport->cancel();
    session.meltCoolingPlan.reset();
    session.benchmark = {};
    session.activeGenerationStepStart.reset();
    session.navigation.pickedSurfaceDirection.reset();
    session.navigation.lastClickPositionPixels.reset();
    session.navigation.landingConfirmedByAction = false;
    ++session.worldRunIdentifier;
    ++session.snapshotRevision;
    session.targetClock = session.confirmedClock = {};
    session.secularThermalState = makeInitialPlanetSecularThermalState(session.activeImpactSeed);
    publishPlanetCoolingSnapshot(session, session.initialPlanet,
                                 refreshPlanet || session.coolingReadings.meltCooling.has_value());
    synchronizePlanetAstronomy(session);
    session.runningClock = session.computing = session.failed = session.advancing = false;
    if (session.launchMode == PlanetLaunchMode::Player && !session.automatedPlayerMcp) {
        startPlayerGenerationSession(session);
    }
}

void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl) {
    switch (timeControl.action) {
    case TimeAction::Reset:
        resetPlanetToOrigin(session, !areSimulationClocksEqual(session.confirmedClock, {}));
        break;
    case TimeAction::Jump:
        static_cast<void>(requestPlanetAdvance(session, timeControl.durationSeconds));
        break;
    case TimeAction::Live:
    case TimeAction::Pause:
    case TimeAction::Stop:
        if (session.advancing) {
            session.targetClock = session.computing ? session.requestedClock : session.confirmedClock;
        }
        session.advancing = false;
        session.runningClock = timeControl.action == TimeAction::Live;
        break;
    }
}

const char* applyPlanetCoveredMelt(PlanetSurfaceSessionState& session, double massFraction, double releaseFraction) {
    if (session.computing || session.advancing) {
        return "Wait for the current planet step.";
    }
    if (session.meltCoolingPlan) {
        return "This timeline already contains a covered melt release.";
    }
    const auto& layer = session.coolingReadings.coveredMeltLayer;
    if (!layer || layer->referencePressureDifferencePascals != 0.0) {
        return "No eligible liquid layer under solid cover.";
    }
    const auto release = simulation::postImpact::startPostImpactCoveredMeltFlow(*layer, massFraction);
    if (!release) {
        return "The selected covered melt release is outside its physical range.";
    }
    const auto next = releaseFraction == 0.0
                          ? std::optional{session.confirmedClock}
                          : planPlanetAdvance(session.confirmedClock, release->durationSeconds * releaseFraction);
    if (!next) {
        return "The covered melt duration cannot advance this clock.";
    }
    session.meltCoolingPlan = simulation::postImpact::PostImpactMeltCoolingPlan{session.confirmedClock, massFraction};
    session.runningClock = false;
    session.targetClock = *next;
    requestPlanetCooling(session, session.targetClock);
    return nullptr;
}

void switchPlanetImpactSeed(PlanetSurfaceSessionState& session, ImpactSeedStep step) {
    const std::uint64_t nextSeed = step == ImpactSeedStep::Next ? session.activeImpactSeed + std::uint64_t{1}
                                                                : session.activeImpactSeed - std::uint64_t{1};
    auto next = evaluateSurfaceCooling({{}, nextSeed, std::nullopt});
    if (!next) {
        std::fprintf(stderr, "[surface] Could not initialize the selected impact seed.\n");
        return;
    }
    session.activeImpactSeed = nextSeed;
    session.initialPlanet = std::move(*next);
    session.inspector->publishPostImpactPlanetOrigin(session.initialPlanet.origin);
    resetPlanetToOrigin(session, true);
}

void pollPlanetCoolingWorker(PlanetSurfaceSessionState& session) {
    auto result = session.coolingWorker->takeReady();
    if (!result) {
        return;
    }
    if (result->worldRunIdentifier != session.worldRunIdentifier) {
        return;
    }
    session.computing = false;
    session.activeGenerationStepStart.reset();
    if (result->cooling && result->secularThermal) {
        const bool wasGenerationComplete = isPlanetGenerationComplete(session.confirmedClock);
        const bool enteringLivePlay = !wasGenerationComplete && isPlanetGenerationComplete(result->clock);
        const bool refreshPlanet = !areSimulationClocksEqual(result->clock, session.confirmedClock) ||
                                   result->cooling->meltCooling != session.coolingReadings.meltCooling;
        session.benchmark.lastStepWallMilliseconds = result->computeWallMilliseconds;
        ++session.benchmark.completedStepCount;
        if (!wasGenerationComplete) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result->computeWallMilliseconds;
        }
        ++session.snapshotRevision;
        session.confirmedClock = result->clock;
        session.secularThermalState = std::move(*result->secularThermal);
        publishPlanetCoolingSnapshot(session, *result->cooling, refreshPlanet);
        if (enteringLivePlay) {
            session.targetClock = session.confirmedClock;
            session.runningClock = false;
        }
        if (session.advancing && areSimulationClocksEqual(session.confirmedClock, session.targetClock)) {
            session.advancing = false;
        }
        synchronizePlanetAstronomy(session);
    } else {
        session.failed = true;
        if (!session.coolingReadings.meltCooling) {
            session.meltCoolingPlan.reset();
        }
        session.runningClock = session.advancing = false;
        session.targetClock = session.confirmedClock;
        std::fprintf(stderr, "[surface] Cooling failed at %.17g + %.17g seconds.\n", result->clock.epochSeconds,
                     result->clock.localSeconds);
    }
}

void advanceLivePlanetClock(PlanetSurfaceSessionState& session, double realSeconds) {
    if (session.advancing && !session.computing) {
        requestPlanetCooling(session, nextPlanetAdvancePublication(session.confirmedClock, session.targetClock));
    } else if (session.runningClock) {
        session.targetClock = advanceSimulationClock(session.targetClock, realSeconds);
        if (!isPlanetGenerationComplete(session.confirmedClock) &&
            compareSimulationClocks(session.targetClock, planetGenerationEnd) >= 0) {
            session.targetClock = planetGenerationEnd;
        }
        const bool reachedRefreshDelta = computeSimulationClockDifferenceSeconds(
                                             session.targetClock, session.confirmedClock) >= liveClockRefreshSeconds;
        const bool reachedGenerationBoundary = !isPlanetGenerationComplete(session.confirmedClock) &&
                                               areSimulationClocksEqual(session.targetClock, planetGenerationEnd);
        if (!session.computing && (reachedRefreshDelta || reachedGenerationBoundary)) {
            requestPlanetCooling(session, session.targetClock);
        }
    }
}

} // namespace derivean::application
