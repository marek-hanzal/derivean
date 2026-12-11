#include "GpuContractTests.hpp"
#include "PlanetTickCollisionChecks.hpp"
#include "gravity/constant/StandardGravity.hpp"

#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"
#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/PlanetState.hpp"
#include "simulation-tick/fn/SimulationTick.hpp"

#include <cstdio>

namespace derivean::application::test {

namespace {
using namespace engine::surfaceExplorer;
using namespace simulation::time;
using namespace simulation::planet;

bool verifyAtomicPublication() {
    SurfacePlayerCollision collision;
    PlanetStepWorker worker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.collision = &collision;
    session.teleport = &teleport;
    session.hasLanded = true;
    session.planetState = initializePlanet().value();
    const auto initialSpin = session.planetState.astronomy.planet.wrappedSpinPhaseRadians;
    constexpr SimulationClock endpoint{0.375};
    const auto candidate = advancePlanet(session.planetState, endpoint);
    if (!candidate || !queueSurfaceMotion(session.motion, {{}, {.forward = 1.0, .jump = true}})) {
        return false;
    }
    const auto begin = [&]() {
        session.pendingMotion = beginSurfaceMotion(session.motion);
        session.pendingExplorer = session.explorer;
        session.pendingPublication = PlanetStepResult{candidate, 0.0};
        session.failed = false;
        session.computing = true;
        return engine::acceptSimulationTick(session.timeline, endpoint);
    };
    if (!begin()) {
        return false;
    }
    completePlanetTick(session);
    if (!session.computing || session.pendingExplorer.altitudeMeters <= 0.0 ||
        !session.pendingMotion->timeline.inputs.empty() ||
        session.pendingMotion->timeline.confirmed.epochSeconds >= endpoint.epochSeconds) {
        return false;
    }
    // A bad worker result discovered after a whole batch of successful
    // collision steps invalidates both candidates and the attempted tick.
    session.pendingPublication->candidate.reset();
    completePlanetTick(session);
    if (!session.failed || session.computing || session.pendingPublication ||
        !areSimulationClocksEqual(session.timeline.confirmedClock, {}) ||
        !areSimulationClocksEqual(session.timeline.targetClock, {}) || session.snapshotRevision != 1 ||
        session.timeline.acceptedTicks != 0 || session.timeline.completedTicks != 0 ||
        session.planetState.clock.epochSeconds != 0.0 ||
        session.planetState.astronomy.planet.wrappedSpinPhaseRadians != initialSpin ||
        session.explorer.altitudeMeters != 0.0 || session.explorer.chartMeters != glm::dvec2{} ||
        session.motion.inputs.size() != 1 || !session.motion.inputs.front().motion.jump) {
        return false;
    }

    auto control = session.explorer;
    auto controlInputs = session.motion;
    SurfacePlayerCollision controlCollision;
    if (wakeSurfaceMotion(controlInputs, control, controlCollision, {endpoint}, planetReferenceRadiusMeters,
                          simulation::gravity::standardGravityMetersPerSecondSquared, 100000.0,
                          &session.terrain) != SimulationProgress::CaughtUp ||
        !begin()) {
        return false;
    }
    for (int attempt = 0; attempt < 5 && session.pendingPublication; ++attempt) {
        completePlanetTick(session);
    }
    return !session.failed && !session.computing && session.snapshotRevision == 2 &&
           session.timeline.completedTicks == 1 && session.motion.inputs.empty() &&
           areSimulationClocksEqual(session.timeline.confirmedClock, endpoint) &&
           session.explorer.chartMeters == control.chartMeters &&
           session.explorer.radialVelocityMetersPerSecond == control.radialVelocityMetersPerSecond &&
           session.planetState.astronomy.planet.wrappedSpinPhaseRadians ==
               candidate->astronomy.planet.wrappedSpinPhaseRadians;
}

void prepareLiveWorld(PlanetSurfaceSessionState& session, SurfacePlayerCollision& collision) {
    session.collision = &collision;
    session.hasLanded = true;
    const auto origin = simulation::chronology::planetGenerationEnd;
    session.timeline.confirmedClock = session.timeline.targetClock = session.motion.confirmed = origin;
    session.planetState = advancePlanet(initializePlanet().value(), origin).value();
}

bool verifyResetLocation() {
    PlanetSurfaceSessionState session;
    SurfacePlayerCollision collision;
    SurfaceTeleport teleport;
    PlanetStepWorker worker;
    prepareLiveWorld(session, collision);
    session.teleport = &teleport;
    session.planetWorker = &worker;
    session.explorer.chartMeters = {9.0, -4.0};
    const auto location = session.explorer;
    return resetPlanetToOrigin(session, session.planetState.configuration, false) &&
           areSimulationClocksEqual(session.timeline.confirmedClock, {}) &&
           session.explorer.chartMeters == location.chartMeters && session.explorer.up == location.up;
}

bool verifyFastForwardAdmission() {
    PlanetSurfaceSessionState session;
    SurfacePlayerCollision collision;
    PlanetStepWorker worker;
    prepareLiveWorld(session, collision);
    session.planetWorker = &worker;
    session.runningClock = true;
    const auto origin = session.timeline.confirmedClock;
    const auto year = simulation::chronology::secondsPerJulianYear;
    session.motion.held.forward = 1.0;
    const auto target = advanceSimulationClock(origin, year);
    if (!requestPlanetAdvance(session, year) || !session.runningClock || session.computing ||
        session.motion.held.forward != 1.0 || !session.controls.movementBlocksAdvance ||
        !areSimulationClocksEqual(session.timeline.targetClock, origin) || session.timeline.acceptedTicks != 0 ||
        session.snapshotRevision != 1 || drivenSurfaceMotionSeconds(session.motion, false, target) != year) {
        return false;
    }
    ui::DiagnosticHud inspector;
    session.navigation.sessionStage = PlanetSessionStage::LivePlay;
    session.controls.lookCaptured = true;
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    session.liveOriginClock = origin;
    SDL_Event openGlobe{};
    openGlobe.key.type = SDL_EVENT_KEY_DOWN;
    openGlobe.key.key = SDLK_TAB;
    openGlobe.key.timestamp = SDL_NS_PER_SECOND / 2;
    if (!handleSurfaceNavigation(openGlobe, nullptr, {1280, 720, 1280, 720}, inspector, session.navigation,
                                 session.controls, session.explorer, planetReferenceRadiusMeters) ||
        !session.navigation.opened) {
        return false;
    }
    queuePlanetSurfaceMotion(session, openGlobe, session.explorer);
    if (session.controls.heldKeys.any() || drivenSurfaceMotionSeconds(session.motion, false, target) != 0.5 ||
        requestPlanetAdvance(session, year)) {
        return false;
    }
    worker.discardPending();
    return session.timeline.acceptedTicks == 1 && session.timeline.completedTicks == 0 &&
           areSimulationClocksEqual(session.timeline.targetClock, target) && !session.controls.movementBlocksAdvance &&
           session.motion.inputs.size() == 1 && !session.runningClock;
}

bool verifyInputDuringTick(unsigned inputCount, double samplesPerSecond) {
    PlanetSurfaceSessionState session;
    SurfacePlayerCollision collision;
    prepareLiveWorld(session, collision);
    const auto origin = session.timeline.confirmedClock;
    for (unsigned index = 1; index <= inputCount; ++index) {
        if (!queueSurfaceMotion(session.motion,
                                {advanceSimulationClock(origin, index / samplesPerSecond), {}, index / 32.0})) {
            return false;
        }
    }
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    const auto period = SDL_NS_PER_SECOND / 128;
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + period);
    if (!session.computing || session.timeline.completedTicks != 0 ||
        session.explorer.yawRadians != SurfaceExplorer{}.yawRadians || session.motion.inputs.size() != inputCount ||
        !session.pendingPublication) {
        return false;
    }
    SDL_Event event{};
    auto pose = requestedSurfacePose(session);
    pose.yawRadians = 1.0;
    queuePlanetSurfaceMotion(session, event, pose);
    pollPlanetStep(session);
    if (session.computing || session.timeline.completedTicks != 1 || session.explorer.yawRadians != inputCount / 32.0 ||
        session.motion.inputs.size() != 1) {
        return false;
    }
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + period * 2);
    return session.timeline.completedTicks == 2 && session.explorer.yawRadians == 1.0 && session.motion.inputs.empty();
}

bool verifyLiveSource(int frequency, SurfaceExplorer& explorer) {
    PlanetSurfaceSessionState session;
    SurfacePlayerCollision collision;
    prepareLiveWorld(session, collision);
    session.controls.lookCaptured = true;
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    const auto start = session.liveOriginNanoseconds;
    ui::DiagnosticHud inspector;
    const auto key = [&](SDL_EventType type, std::uint64_t elapsedNanoseconds) {
        SDL_Event event{};
        event.key.type = type;
        event.key.timestamp = start + elapsedNanoseconds;
        event.key.scancode = SDL_SCANCODE_W;
        event.key.key = SDLK_W;
        auto pose = requestedSurfacePose(session);
        static_cast<void>(handlePlanetSurfaceInput(event, nullptr, inspector, pose, session.controls));
        queuePlanetSurfaceMotion(session, event, pose);
    };
    bool pressed = false;
    bool released = false;
    for (int frame = 1; frame <= frequency; ++frame) {
        const auto elapsed = static_cast<std::uint64_t>(frame) * SDL_NS_PER_SECOND / frequency;
        if (elapsed > 200'000'000 && elapsed < 700'000'000) {
            continue;
        }
        if (!pressed && elapsed >= 213'000'000) {
            key(SDL_EVENT_KEY_DOWN, 213'000'000);
            pressed = true;
        }
        if (!released && elapsed >= 617'000'000) {
            key(SDL_EVENT_KEY_UP, 617'000'000);
            released = true;
        }
        advanceLivePlanetClock(session, start + elapsed);
    }
    for (int attempt = 0; attempt < 10; ++attempt) {
        advanceLivePlanetClock(session, start + SDL_NS_PER_SECOND);
    }
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Pause});
    advanceLivePlanetClock(session, start + 600 * SDL_NS_PER_SECOND);
    explorer = session.explorer;
    return session.timeline.completedTicks == 128 && session.timeline.acceptedTicks == 128 &&
           session.snapshotRevision == 129 && glm::length(explorer.chartMeters) > 1.0 &&
           areSimulationClocksEqual(session.timeline.confirmedClock,
                                    advanceSimulationClock(simulation::chronology::planetGenerationEnd, 1.0));
}
} // namespace

bool verifyPlanetTicks() {
    const bool atomic = verifyAtomicPublication();
    // The sixteenth motion interval may reach the endpoint with its final input still pending.
    const bool sealed = verifyInputDuringTick(24, 4096.0) && verifyInputDuringTick(16, 2048.0);
    const bool fastForward = verifyFastForwardAdmission();
    SurfaceExplorer slow, regular, fast;
    const bool replay = verifyLiveSource(30, slow) && verifyLiveSource(60, regular) && verifyLiveSource(144, fast) &&
                        slow.chartMeters == regular.chartMeters && regular.chartMeters == fast.chartMeters;
    std::printf("[planet-ticks] rollback and retry=%d paced replay=%d sealed inputs=%d fast forward=%d\n", atomic,
                replay, sealed, fastForward);
    return atomic && sealed && replay && fastForward && verifyResetLocation() && verifyBoundedPlanetTick(false) &&
           verifyBoundedPlanetTick(true);
}
} // namespace derivean::application::test
