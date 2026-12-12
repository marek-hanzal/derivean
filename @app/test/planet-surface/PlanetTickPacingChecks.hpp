#pragma once

#include "PlanetTickTestSteps.hpp"
#include "convection/fn/MixMantle.hpp"
#include "interior/fn/ShellGeometry.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"
#include "planet/fn/PlanetState.hpp"

#include <memory>
#include <optional>
#include <utility>

namespace derivean::application::test {

// Isolate desktop pacing with the real live clock and a stationary mantle.
// Leave the thermal solver and its full history to the simulation tests.
inline std::optional<simulation::planet::PlanetState> settledLivePlanet() {
    using namespace simulation::planet;
    const auto origin = simulation::chronology::planetGenerationEnd;
    auto before = initializePlanet({.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}).value();
    before.clock = simulation::time::advanceSimulationClock(origin, -0.25);
    auto settled = std::make_shared<PlanetMaterials>(*before.materials);
    auto& ocean = settled->magmaOcean;
    const double specificEnthalpy = ocean.enthalpyJoules / ocean.silicateMassKilograms;
    for (auto& layer : ocean.layers) {
        for (std::size_t column = 0; column < layer.portions.size(); ++column) {
            const double mass = simulation::interior::cellVolumeCubicMeters(layer.shell, *before.grid, column) *
                                layer.shell.referenceDensityKilogramsPerCubicMeter;
            layer.portions[column].enthalpyJoules = specificEnthalpy * mass;
        }
    }
    if (!simulation::convection::mixMantle(ocean, *before.grid, {}, {}, settled->mantleStep) ||
        ocean.maximumNormalizedMixingRatePerSecond != 0.0) {
        std::fprintf(stderr, "[planet-ticks] Uniform mantle rate %.17g/s, expected zero.\n",
                     ocean.maximumNormalizedMixingRatePerSecond);
        return std::nullopt;
    }
    before.materials = std::move(settled);
    return advancePlanet(before, origin);
}

inline void preparePacingSession(PlanetSurfaceSessionState& session, PlanetStepWorker& worker,
                                 PlayerMotionWorker& playerWorker, const simulation::planet::PlanetState& planet) {
    session.playerWorker = &playerWorker;
    session.planetWorker = &worker;
    session.planetState = planet;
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
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + 16 * (SDL_NS_PER_SECOND / 128));
    session.hasLanded = true;
    return session.timeline.acceptedTicks == 1 && drainPlanet(session) && session.timeline.completedTicks == 16 &&
           runPlayerStep(session) && simulation::time::areSimulationClocksEqual(session.motion.confirmed, {15.0 / 128});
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

inline bool verifyMovementBudget(const simulation::planet::PlanetState& planet) {
    using namespace simulation::time;
    using Action = orbit::DesktopTimeControl::Action;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    session.planetState.clock = advanceSimulationClock(planet.clock, -1.0);
    session.timeline.targetClock = session.timeline.confirmedClock = session.planetState.clock;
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

inline bool verifyFinalGenerationPulse(const simulation::planet::PlanetState& planet) {
    using namespace simulation::time;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);
    constexpr double remainingSeconds = 1.0 / 256;
    session.planetState.clock = advanceSimulationClock(planet.clock, -remainingSeconds);
    session.timeline.targetClock = session.timeline.confirmedClock = session.planetState.clock;
    session.controls.heldKeys.set(SDL_SCANCODE_W);
    applyPlanetTimeControl(session, {orbit::DesktopTimeControl::Action::Live});
    advanceLivePlanetClock(session, session.liveOriginNanoseconds + SDL_NS_PER_SECOND / 4);
    return drainPlanet(session) && !session.runningClock && runPlayerStep(session) && playerStopped(session) &&
           areSimulationClocksEqual(session.timeline.confirmedClock, planet.clock) &&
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
    for (int frame = 1; frame <= frequency; ++frame) {
        const auto elapsed = static_cast<std::uint64_t>(frame) * SDL_NS_PER_SECOND / frequency;
        if (!pressed && elapsed >= 213'000'000) {
            key(SDL_EVENT_KEY_DOWN, 213'000'000);
            pressed = true;
        }
        if (!released && elapsed >= 617'000'000) {
            key(SDL_EVENT_KEY_UP, 617'000'000);
            released = true;
        }
        advanceLivePlanetClock(session, start + elapsed);
        if (!drainPlanet(session) || !runPlayerStep(session)) {
            return false;
        }
    }
    explorer = session.explorer;
    return session.timeline.completedTicks == 128 &&
           simulation::time::areSimulationClocksEqual(session.motion.confirmed, {1.0}) &&
           glm::length(explorer.chartMeters) > 1.0;
}
} // namespace derivean::application::test
