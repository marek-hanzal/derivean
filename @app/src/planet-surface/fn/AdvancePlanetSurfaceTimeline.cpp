#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-session/fn/PlanetSessionTransitions.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-site/fn/BuildSurfaceSpawn.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/PlanetState.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::application {

namespace {

using namespace simulation::time;
using namespace simulation::chronology;
using TimeAction = orbit::DesktopTimeControl::Action;
constexpr double planetSurfaceRadiusMeters = simulation::planet::planetReferenceRadiusMeters;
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

bool beginPlanetTick(PlanetSurfaceSessionState& session, const SimulationClock& target, bool manual) try {
    if (!engine::acceptSimulationTick(session.timeline, target)) {
        return false;
    }
    session.pendingMotion.emplace(engine::surfaceExplorer::beginSurfaceMotion(session.motion));
    session.pendingExplorer = session.explorer;
    session.computing = true;
    session.failed = false;
    if (!isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        session.activeGenerationStepStart = std::chrono::steady_clock::now();
    }
    if (manual) {
        session.planetWorker->request({session.planetState, target});
    } else {
        // A live wake can drain several due ticks. Keep the same candidate and commit boundary
        // without waiting for another display frame between successive short steps.
        const auto start = std::chrono::steady_clock::now();
        auto planet = simulation::planet::advancePlanet(session.planetState, target);
        const auto elapsed = std::chrono::steady_clock::now() - start;
        session.pendingPublication =
            PlanetStepResult{std::move(planet), std::chrono::duration<double, std::milli>(elapsed).count()};
    }
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[surface] Tick admission failed: %s\n", failure.what());
    rejectPlanetTick(session);
    return false;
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
    if (!beginPlanetTick(session, *next, true)) {
        return "Could not admit the requested simulation tick.";
    }
    session.controls.movementBlocksAdvance = false;
    session.runningClock = false;
    session.advancing = true;
    return nullptr;
}

void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance) {
    setPlanetLayer(session, engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface);
    preparePlayerGenerationGlobe(session.window, session.viewport, *session.inspector, session.navigation,
                                 session.controls, *session.teleport, session.explorer,
                                 session.planetState.astronomy.moon, planetSurfaceRadiusMeters, session.hasLanded);
    if (advance) {
        static_cast<void>(requestPlanetAdvance(session, planetGenerationEnd.epochSeconds));
    }
}

bool resetPlanetToOrigin(PlanetSurfaceSessionState& session, simulation::planet::PlanetConfiguration configuration,
                         bool resumeGeneration) try {
    auto initial = simulation::planet::initializePlanet(configuration);
    if (!initial) {
        return false;
    }
    auto map = render::world::buildPlanetSurfaceMap(initial->grid, session.nextSurfaceMapRevision,
                                                    session.worldRunIdentifier + 1U, session.snapshotRevision + 1U);
    auto relief = engine::surfaceExplorer::buildPlanetarySurfaceRelief(initial->grid);
    auto explorer = buildSurfaceSpawn(initial->grid.get());
    session.planetWorker->discardPending();
    session.collision->invalidateTerrain();
    session.terrain.planetaryCells = std::move(relief);
    ++session.terrain.revision;
    session.explorer = explorer;
    session.stream = {};
    session.surfaceMap = std::move(map);
    ++session.nextSurfaceMapRevision;
    session.planetState = std::move(*initial);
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
    session.controls.heldKeys.reset();
    session.controls.movementBlocksAdvance = false;
    session.controls.jump = false;
    if (session.navigation.opened) {
        keepGlobeCameraOutsideMoon(session.navigation.camera, session.planetState.astronomy.moon,
                                   planetSurfaceRadiusMeters);
    }
    session.runningClock = session.computing = session.failed = session.advancing = false;
    if (session.launchMode == PlanetLaunchMode::Player && session.window) {
        startPlayerGenerationSession(session, resumeGeneration);
    }
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "[planet] Initialization failed: %s\n", failure.what());
    return false;
}

void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl) {
    switch (timeControl.action) {
    case TimeAction::Reset:
        static_cast<void>(resetPlanetToOrigin(session, session.planetState.configuration, true));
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

void pollPlanetStep(PlanetSurfaceSessionState& session) {
    if (session.computing) {
        completePlanetTick(session);
    }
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
        if (!next || !beginPlanetTick(session, *next, false)) {
            session.runningClock = false;
            return;
        }
        ++session.liveTicksIssued;
        completePlanetTick(session);
    }
}

} // namespace derivean::application
