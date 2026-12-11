#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

namespace {

using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
// Only the desktop pacer reads wall time. Both rates have integral nanosecond
// periods. A stalled frame leaves unsent pulses due on subsequent calls.
constexpr std::uint64_t playerTickNanoseconds = SDL_NS_PER_SECOND / 128;
constexpr std::uint64_t generationTickNanoseconds = SDL_NS_PER_SECOND / 4;

void startLiveSource(PlanetSurfaceSessionState& session) {
    session.liveOriginNanoseconds = SDL_GetTicksNS();
    session.liveOriginClock = session.timeline.targetClock;
    session.liveTicksIssued = 0;
    session.runningClock = true;
}

bool beginPlanetTick(PlanetSurfaceSessionState& session, const SimulationClock& target) try {
    if (!engine::acceptSimulationTick(session.timeline, target)) {
        return false;
    }
    session.pendingMotion.emplace(engine::surfaceExplorer::beginSurfaceMotion(session.motion));
    session.pendingExplorer = session.explorer;
    session.computing = true;
    session.failed = false;
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick admission failed: %s\n", failure.what());
    rejectPlanetTick(session);
    return false;
}

void requestPlanetCooling(PlanetSurfaceSessionState& session, const SimulationClock& clock) try {
    session.requestedClock = clock;
    if (!isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        session.activeGenerationStepStart = std::chrono::steady_clock::now();
    }
    session.coolingWorker->request({
        clock,
        session.activeImpactSeed,
        simulation::sphere::standardPlanetarySubdivisionLevel,
        session.worldRunIdentifier,
    });
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick scheduling failed: %s\n", failure.what());
    rejectPlanetTick(session);
}

} // namespace

const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds) {
    if (engine::hasUnfinishedTick(session.timeline)) {
        return "A step is already computing. Poll game_get_state.";
    }
    if (isPlanetGenerationComplete(session.timeline.confirmedClock) && durationSeconds > maximumLiveAdvanceSeconds) {
        return "Live fast-forward is limited to one Julian year per request.";
    }
    const auto next = planPlanetAdvance(session.timeline.confirmedClock, durationSeconds);
    if (!next) {
        return "The requested duration cannot advance this clock.";
    }
    // A held direction cannot be released inside a sealed tick. Budget at
    // most 128 batches of 16 driven intervals at 128 Hz for a manual jump.
    // Stationary time and already scheduled key releases are inexpensive.
    constexpr double maximumDrivenSeconds = 16.0;
    if (session.hasLanded && engine::surfaceExplorer::drivenSurfaceMotionSeconds(
                                 session.motion, session.explorer.flying, *next) > maximumDrivenSeconds) {
        session.controls.movementBlocksAdvance = true;
        return "Release movement before fast-forwarding or request at most 16 seconds of driven movement.";
    }
    if (!beginPlanetTick(session, *next)) {
        return "Could not admit the requested simulation tick.";
    }
    session.controls.movementBlocksAdvance = false;
    session.runningClock = false;
    session.progressClock = session.timeline.confirmedClock;
    session.advancing = true;
    requestPlanetCooling(session,
                         nextPlanetProgressTarget(session.timeline.confirmedClock, session.timeline.targetClock));
    return nullptr;
}

void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance) {
    setPlanetLayer(session, engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface);
    preparePlayerGenerationGlobe(session.window, session.viewport, *session.inspector, session.navigation,
                                 session.controls, *session.teleport, session.explorer, session.astronomy.moon,
                                 planetSurfaceRadiusMeters, session.hasLanded);
    if (advance) {
        static_cast<void>(requestPlanetAdvance(session, planetGenerationEnd.epochSeconds));
    }
}

void resetPlanetToOrigin(PlanetSurfaceSessionState& session, bool refreshPlanet, bool resumeGeneration) {
    session.coolingWorker->discardPending();
    session.teleport->cancel();
    session.benchmark = {};
    session.activeGenerationStepStart.reset();
    session.navigation.pickedSurfaceDirection.reset();
    session.navigation.lastClickPositionPixels.reset();
    session.navigation.landingConfirmedByAction = false;
    ++session.worldRunIdentifier;
    ++session.snapshotRevision;
    session.timeline = {};
    session.motion = {};
    session.pendingMotion = {};
    session.pendingPublication.reset();
    session.progressClock = {};
    session.controls.heldKeys.reset();
    session.controls.movementBlocksAdvance = false;
    session.controls.jump = false;
    publishPlanetCoolingSnapshot(session, session.initialSecularThermalState, refreshPlanet);
    synchronizePlanetAstronomy(session);
    session.runningClock = session.computing = session.failed = session.advancing = false;
    if (session.launchMode == PlanetLaunchMode::Player && session.window) {
        startPlayerGenerationSession(session, resumeGeneration);
    }
}

void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl) {
    switch (timeControl.action) {
    case TimeAction::Reset:
        resetPlanetToOrigin(session, !areSimulationClocksEqual(session.timeline.confirmedClock, {}));
        break;
    case TimeAction::Jump:
        static_cast<void>(requestPlanetAdvance(session, timeControl.durationSeconds));
        break;
    case TimeAction::Live:
        if (!session.runningClock) {
            startLiveSource(session);
        }
        break;
    case TimeAction::Pause:
    case TimeAction::Stop:
        // An admitted tick still owns its full endpoint.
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
    if (!session.computing) {
        return;
    }
    if (!session.pendingPublication && (session.advancing || toApproximateTotalSeconds(session.timeline.targetClock) !=
                                                                 session.secularThermalState.elapsedSeconds)) {
        auto result = session.coolingWorker->takeReady();
        if (!result || result->worldRunIdentifier != session.worldRunIdentifier ||
            !areSimulationClocksEqual(result->clock, session.requestedClock)) {
            return;
        }
        if (!result->secularThermal) {
            rejectPlanetTick(session);
            return;
        }
        session.benchmark.lastStepWallMilliseconds = result->computeWallMilliseconds;
        if (!isPlanetGenerationComplete(session.timeline.confirmedClock)) {
            session.benchmark.cumulativeGenerationWallMilliseconds += result->computeWallMilliseconds;
        }
        session.progressClock = result->clock;
        if (!areSimulationClocksEqual(result->clock, session.timeline.targetClock)) {
            // Only the progress indicator may see an intermediate age.
            requestPlanetCooling(session, nextPlanetProgressTarget(result->clock, session.timeline.targetClock));
            return;
        }
        session.pendingPublication = std::move(result);
    }
    completePlanetTick(session);
}

void advanceLivePlanetClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds) {
    if (!session.runningClock || nowNanoseconds < session.liveOriginNanoseconds) {
        return;
    }
    const auto period =
        isPlanetGenerationComplete(session.timeline.confirmedClock) ? playerTickNanoseconds : generationTickNanoseconds;
    const auto dueTicks = (nowNanoseconds - session.liveOriginNanoseconds) / period;
    constexpr int maximumAdmissionsPerWake = 16;
    for (int count = 0; count < maximumAdmissionsPerWake && session.liveTicksIssued < dueTicks; ++count) {
        if (engine::hasUnfinishedTick(session.timeline) || !session.runningClock) {
            return;
        }
        const double seconds = static_cast<double>(period) / static_cast<double>(SDL_NS_PER_SECOND);
        const auto next = planPlanetAdvance(session.timeline.confirmedClock, seconds);
        if (!next || !beginPlanetTick(session, *next)) {
            rejectPlanetTick(session);
            return;
        }
        ++session.liveTicksIssued;
        if (toApproximateTotalSeconds(*next) != session.secularThermalState.elapsedSeconds) {
            requestPlanetCooling(session, *next);
            return;
        }
        // At deep epochs many distinct instants share a geological projection.
        // Reuse that immutable sample and still advance movement and astronomy.
        completePlanetTick(session);
    }
}

} // namespace derivean::application
