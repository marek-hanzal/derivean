#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>
#include <utility>

namespace derivean::application {

namespace {

using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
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
    session.liveAdvancePublicationStepSeconds = computeLiveTimelapsePublicationStepSeconds(durationSeconds);
    session.advancing = true;
    requestPlanetCooling(session, nextPlanetAdvancePublication(session.confirmedClock, session.targetClock,
                                                               session.liveAdvancePublicationStepSeconds));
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
    session.benchmark = {};
    session.activeGenerationStepStart.reset();
    session.navigation.pickedSurfaceDirection.reset();
    session.navigation.lastClickPositionPixels.reset();
    session.navigation.landingConfirmedByAction = false;
    ++session.worldRunIdentifier;
    ++session.snapshotRevision;
    session.targetClock = session.confirmedClock = {};
    session.liveAdvancePublicationStepSeconds = minimumLiveTimelapsePublicationSeconds;
    publishPlanetCoolingSnapshot(session, session.initialSecularThermalState, refreshPlanet);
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
        if (session.advancing) {
            session.targetClock = session.computing ? session.requestedClock : session.confirmedClock;
        }
        session.advancing = false;
        session.runningClock = true;
        break;
    case TimeAction::Pause:
    case TimeAction::Stop:
        session.targetClock = session.computing ? session.requestedClock : session.confirmedClock;
        session.advancing = false;
        session.runningClock = false;
        break;
    }
}

void switchPlanetImpactSeed(PlanetSurfaceSessionState& session, ImpactSeedStep step) {
    const std::uint64_t nextSeed = step == ImpactSeedStep::Next ? session.activeImpactSeed + std::uint64_t{1}
                                                                : session.activeImpactSeed - std::uint64_t{1};
    auto nextState = makeInitialPlanetSecularThermalState(nextSeed);
    if (!nextState.lastAdvanceSucceeded) {
        std::fprintf(stderr, "[surface] Could not initialize the selected impact seed.\n");
        return;
    }
    session.activeImpactSeed = nextSeed;
    session.initialSecularThermalState = std::move(nextState);
    publishPlanetOriginSummary(*session.inspector, session.initialSecularThermalState);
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
    if (result->secularThermal) {
        const bool wasGenerationComplete = isPlanetGenerationComplete(session.confirmedClock);
        const bool enteringLivePlay = !wasGenerationComplete && isPlanetGenerationComplete(result->clock);
        const bool refreshPlanet = !areSimulationClocksEqual(result->clock, session.confirmedClock);
        session.benchmark.lastStepWallMilliseconds = result->computeWallMilliseconds;
        ++session.benchmark.completedStepCount;
        if (!wasGenerationComplete) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result->computeWallMilliseconds;
        }
        ++session.snapshotRevision;
        session.confirmedClock = result->clock;
        publishPlanetCoolingSnapshot(session, std::move(*result->secularThermal), refreshPlanet);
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
        session.runningClock = session.advancing = false;
        session.targetClock = session.confirmedClock;
        std::fprintf(stderr, "[surface] Cooling failed at %.17g + %.17g seconds.\n", result->clock.epochSeconds,
                     result->clock.localSeconds);
    }
}

void advanceLivePlanetClock(PlanetSurfaceSessionState& session, double realSeconds) {
    if (session.advancing && !session.computing) {
        requestPlanetCooling(session, nextPlanetAdvancePublication(session.confirmedClock, session.targetClock,
                                                                   session.liveAdvancePublicationStepSeconds));
    } else if (session.runningClock) {
        constexpr double maximumLiveCatchUpLagSeconds = 5.0;
        const SimulationClock& liveBaselineClock = session.computing ? session.requestedClock : session.confirmedClock;
        if (compareSimulationClocks(session.targetClock, liveBaselineClock) < 0) {
            session.targetClock = liveBaselineClock;
        }
        session.targetClock = advanceSimulationClock(session.targetClock, realSeconds);
        const double lagSeconds = computeSimulationClockDifferenceSeconds(session.targetClock, liveBaselineClock);
        if (lagSeconds > maximumLiveCatchUpLagSeconds) {
            // Intentional spiral-of-death cap during OS sleeps or long stalls so live 1x play cannot accumulate
            // unbounded catch-up debt behind the active baseline clock.
            session.targetClock = advanceSimulationClock(liveBaselineClock, maximumLiveCatchUpLagSeconds);
        }
        if (!isPlanetGenerationComplete(liveBaselineClock) &&
            compareSimulationClocks(session.targetClock, planetGenerationEnd) >= 0) {
            session.targetClock = planetGenerationEnd;
        }
        if (!session.computing) {
            const bool reachedRefreshDelta =
                computeSimulationClockDifferenceSeconds(session.targetClock, session.confirmedClock) >=
                liveClockRefreshSeconds;
            const bool reachedGenerationBoundary = !isPlanetGenerationComplete(session.confirmedClock) &&
                                                   areSimulationClocksEqual(session.targetClock, planetGenerationEnd);
            if (reachedRefreshDelta || reachedGenerationBoundary) {
                requestPlanetCooling(session, session.targetClock);
            }
        }
    }
}

} // namespace derivean::application
