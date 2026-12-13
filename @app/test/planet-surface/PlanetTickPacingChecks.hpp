#pragma once

#include "../../../@simulation/test/LiquidBoundary.hpp"
#include "PlanetTickTestSteps.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet/fn/EvaluatePlanet.hpp"
#include "planet/fn/PlanetState.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"

#include <algorithm>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::application::test {

// Start a hot test fixture at the last thermal anchor before generation ends. Compute only
// the interval under test, including its continuation for a pulse clipped at the boundary.
inline std::optional<simulation::planet::PlanetState> planetAtHandoff(double remainingSeconds) {
    using namespace simulation::planet;
    using namespace simulation::time;
    const auto end = simulation::chronology::planetGenerationEnd;
    auto before = initializePlanet().value();
    while (compareSimulationClocks(nextThermalAnchor(before.clock), end) < 0) {
        before.clock = nextThermalAnchor(before.clock);
    }
    before.thermal.anchor = before.clock;
    simulation::test::setLiquidBoundary(before);
    if (!evaluatePlanet(before)) {
        return std::nullopt;
    }
    return advancePlanet(before, advanceSimulationClock(end, -remainingSeconds));
}

inline void preparePacingSession(PlanetSurfaceSessionState& session, PlanetStepWorker& worker,
                                 PlayerMotionWorker& playerWorker, const simulation::planet::PlanetState& planet) {
    session.playerWorker = &playerWorker;
    session.planetWorker = &worker;
    session.planetState = planet;
    prepareTickMap(session);
    session.timeline.targetClock = session.timeline.confirmedClock = session.planetState.clock;
    session.hasLanded = true;
    session.controls.lookCaptured = true;
}

inline bool verifyLandingDuringBatch(const simulation::planet::PlanetState& planet) {
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    session.hasLanded = false;
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    const auto now = session.liveOriginNanoseconds + 16 * (SDL_NS_PER_SECOND / 128);
    advanceLivePlanetClock(session, now);
    session.hasLanded = true;
    return session.timeline.acceptedTicks == 1 && drainDuePulses(session, now) &&
           session.timeline.completedTicks == 16 && runPlayerStep(session) &&
           simulation::time::areSimulationClocksEqual(session.motion.confirmed, {15.0 / 128});
}

inline bool verifyBoundedPacing(const simulation::planet::PlanetState& planet) {
    using namespace simulation::time;
    using Action = orbit::DesktopTimeControl::Action;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    applyPlanetTimeControl(session, {Action::Live});
    const auto start = session.liveOriginNanoseconds;
    constexpr auto period = SDL_NS_PER_SECOND / 128;
    const auto late = start + 10 * SDL_NS_PER_SECOND;
    advanceLivePlanetClock(session, start + period);
    session.controls.heldKeys.reset();
    queuePlanetSurfaceMotion(session, late, session.explorer);
    advanceLivePlanetClock(session, late);
    if (!drainPlanet(session) || !runPlayerStep(session) ||
        !areSimulationClocksEqual(session.motion.confirmed, {1.0 / 128}) || session.motion.held.forward != 0.0 ||
        !session.motion.inputs.empty()) {
        return false;
    }
    const auto stopped = session.explorer.chartMeters;
    advanceLivePlanetClock(session, late);
    if (!drainPlanet(session) || !runPlayerStep(session)) {
        return false;
    }
    advanceLivePlanetClock(session, late);
    return !session.computing && session.timeline.completedTicks == 2 &&
           areSimulationClocksEqual(session.motion.confirmed, {2.0 / 128}) && session.explorer.chartMeters == stopped;
}

inline bool verifyMovementBudget() {
    using namespace simulation::time;
    using Action = orbit::DesktopTimeControl::Action;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, simulation::planet::initializePlanet().value());
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    applyPlanetTimeControl(session, {Action::Live});
    const auto start = session.liveOriginNanoseconds;
    auto pose = session.explorer;
    // Each distinct control time splits a collision interval. One generation
    // pulse contains more than the worker budget of 64 such intervals.
    for (unsigned index = 1; index <= 100; ++index) {
        pose.yawRadians += 0.001;
        queuePlanetSurfaceMotion(session, start + index * 2'000'000, pose);
    }
    advanceLivePlanetClock(session, start + SDL_NS_PER_SECOND / 4);
    if (!drainPlanet(session)) {
        return false;
    }
    advancePlayerClock(session);
    session.controls.heldKeys.reset();
    queuePlanetSurfaceMotion(session, start + SDL_NS_PER_SECOND, pose);
    applyPlanetTimeControl(session, {Action::Pause});
    if (!collectPlayerStep(session) || playerStopped(session) || session.motion.inputs.empty() ||
        compareSimulationClocks(session.motion.confirmed, {}) <= 0 ||
        compareSimulationClocks(session.motion.confirmed, session.playerTargetClock) >= 0) {
        return false;
    }
    for (unsigned wake = 0; wake < 3 && !playerStopped(session); ++wake) {
        if (!runPlayerStep(session)) {
            return false;
        }
    }
    return playerStopped(session) && !session.playerMotionFailed && session.motion.held.forward == 0.0 &&
           session.explorer.yawRadians == pose.yawRadians &&
           areSimulationClocksEqual(session.motion.confirmed, {0.25}) &&
           areSimulationClocksEqual(session.playerTargetClock, {0.25}) && session.timeline.completedTicks == 1;
}

inline bool verifyRejectedMotion(const simulation::planet::PlanetState& planet) {
    using namespace simulation::time;
    using namespace engine::surfaceExplorer;
    using Action = orbit::DesktopTimeControl::Action;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    applyPlanetTimeControl(session, {Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND / 128);
    if (!drainPlanet(session)) {
        return false;
    }
    // A backwards motion request must fail. A release arriving during the failed
    // solve must remain ordered after the press and survive a subsequent retry.
    playerWorker.request({session.terrain,
                          planet.grid->planetRadiusMeters,
                          session.playerPlacementRevision,
                          session.explorer,
                          beginSurfaceMotion(session.motion),
                          {-1.0},
                          MotionBoundary::TickEndpoint});
    session.controls.heldKeys.reset();
    queuePlanetSurfaceMotion(session, session.liveOriginNanoseconds + 1, session.explorer);
    if (!collectPlayerStep(session) || !session.playerMotionFailed || !playerStopped(session) ||
        !areSimulationClocksEqual(session.motion.confirmed, {}) ||
        !areSimulationClocksEqual(session.playerTargetClock, {1.0 / 128})) {
        return false;
    }
    advancePlayerClock(session);
    if (playerWorker.pending() || session.motion.inputs.size() != 2) {
        return false;
    }
    applyPlanetTimeControl(session, {Action::Live});
    advancePlayerClock(session);
    auto turn = requestedSurfacePose(session);
    turn.yawRadians += 0.5;
    queuePlanetSurfaceMotion(session, session.liveOriginNanoseconds, turn);
    return collectPlayerStep(session) && surfaceCameraPose(session).yawRadians == turn.yawRadians &&
           runPlayerStep(session) && session.explorer.yawRadians == turn.yawRadians && !session.playerMotionFailed &&
           session.motion.held.forward == 0.0 && session.motion.inputs.empty() &&
           areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock);
}

inline bool verifyFinalGenerationPulse() {
    using namespace simulation::time;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    constexpr double remainingSeconds = 1.0 / 256;
    const auto before = planetAtHandoff(remainingSeconds);
    if (!before) {
        return false;
    }
    preparePacingSession(session, worker, playerWorker, *before);
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND / 4);
    return drainPlanet(session) && !session.runningClock && runPlayerStep(session) && playerStopped(session) &&
           areSimulationClocksEqual(session.timeline.confirmedClock, simulation::chronology::planetGenerationEnd) &&
           areSimulationClocksEqual(session.playerTargetClock, {remainingSeconds}) &&
           areSimulationClocksEqual(session.motion.confirmed, {remainingSeconds});
}

inline bool verifyLiveSource(const simulation::planet::PlanetState& planet, int frequency,
                             engine::surfaceExplorer::SurfaceExplorer& explorer) {
    PlanetStepWorker worker;
    PlanetSurfaceSessionState session;
    PlayerMotionWorker playerWorker;
    preparePacingSession(session, worker, playerWorker, planet);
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
    // Sixteen live pulses exercise multi-tick frames at 30/60 Hz and empty frames at 144 Hz.
    constexpr auto duration = SDL_NS_PER_SECOND / 8;
    for (int frame = 1; frame <= (frequency + 7) / 8; ++frame) {
        const auto elapsed =
            std::min<std::uint64_t>(duration, static_cast<std::uint64_t>(frame) * SDL_NS_PER_SECOND / frequency);
        if (!pressed && elapsed >= 13'000'000) {
            key(SDL_EVENT_KEY_DOWN, 13'000'000);
            pressed = true;
        }
        if (!released && elapsed >= 97'000'000) {
            key(SDL_EVENT_KEY_UP, 97'000'000);
            released = true;
        }
        advanceLivePlanetClock(session, start + elapsed);
        if (!drainDuePulses(session, start + elapsed) || !runPlayerStep(session)) {
            return false;
        }
    }
    explorer = session.explorer;
    return session.timeline.completedTicks == 16 &&
           simulation::time::areSimulationClocksEqual(session.motion.confirmed, {0.125}) &&
           glm::length(explorer.chartMeters) > 0.0;
}
} // namespace derivean::application::test
