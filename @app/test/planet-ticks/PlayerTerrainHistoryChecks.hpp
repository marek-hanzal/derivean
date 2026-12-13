#pragma once

#include "planet-surface-input/constant/PlayerMotionBudget.hpp"
#include "planet-surface-input/fn/StepPlayer.hpp"
#include "planet-surface/PlanetTickPacingChecks.hpp"
#include "planet-surface/fn/CompletePlanetTick.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <cstdio>

namespace derivean::application::test {

inline bool verifyPlayerRelease(const simulation::planet::PlanetState& planet, PlanetStepWorker& worker,
                                PlayerMotionWorker& playerWorker) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);

    // One wake can finish the motion but cannot also consume its release.
    constexpr double duration = static_cast<double>(playerMotionStepsPerWake) / 128.;
    constexpr SimulationClock endpoint{duration};
    const TimedSurfaceMotion command{.motion = {.vertical = 1.}, .flying = true};
    if (stepPlayer(session, command, duration)) {
        return false;
    }
    advancePlayerClock(session);
    if (playerWorker.pending() || !session.steppingPlayer || !areSimulationClocksEqual(session.playerTargetClock, {})) {
        return false;
    }
    rejectPlanetTick(session);
    if (!playerStopped(session) || session.steppingPlayer || !session.motion.inputs.empty() ||
        !areSimulationClocksEqual(session.playerTargetClock, {}) || session.explorer.flying) {
        return false;
    }

    if (stepPlayer(session, command, duration) || !drainPlanet(session) || !runPlayerStep(session) ||
        playerStopped(session) || !session.steppingPlayer || !session.explorer.flying ||
        session.motion.inputs.size() != 1 || session.motion.held.vertical != 1. ||
        !areSimulationClocksEqual(session.motion.confirmed, endpoint)) {
        return false;
    }
    const double height = session.explorer.altitudeMeters;
    return runPlayerStep(session) && playerStopped(session) && !session.steppingPlayer && !session.playerMotionFailed &&
           session.motion.held.vertical == 0. && session.explorer.altitudeMeters == height &&
           areSimulationClocksEqual(session.motion.confirmed, endpoint) &&
           areSimulationClocksEqual(session.playerTargetClock, endpoint);
}

inline bool verifyDelayedTerrainRelease(const simulation::planet::PlanetState& planet, PlanetStepWorker& worker,
                                        PlayerMotionWorker& playerWorker) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    PlanetSurfaceSessionState session;
    preparePacingSession(session, worker, playerWorker, planet);

    // Past grants change support twice. An airborne player hits the raised deck
    // and stays grounded when it lowers. Projection alone must not end the fall early.
    session.playerBeforeTerrainChanges.altitudeMeters = 10.;
    session.playerBeforeTerrainChanges.radialVelocityMetersPerSecond = -1.;
    session.playerTerrainHistory.push_back({{1. / 128.}, session.terrain});
    auto raised = std::make_shared<SurfaceRelief>();
    raised->reference = makeSurfaceVoxelColumn(12.);
    session.playerTerrainHistory.push_back({{2. / 128.}, raised});
    constexpr SimulationClock endpoint{static_cast<double>(playerMotionStepsPerWake) / 128.};
    session.playerTargetClock = endpoint;
    session.motion.held.forward = 1.;
    if (!queueSurfaceMotion(session.motion, {.clock = session.playerTargetClock}) ||
        requestPlanetAdvance(session, 1. / 128.) || !drainPlanet(session) || session.playerTerrainHistory.size() != 3 ||
        !runPlayerStep(session)) {
        return false;
    }
    // The manual jump grants no travel. The old terrain must remain available until
    // the release at the end of the last paid interval is consumed on the next wake.
    if (session.playerTerrainHistory.size() != 1 || session.motion.held.forward != 1. ||
        session.motion.inputs.size() != 1 || session.playerBeforeTerrainChanges.altitudeMeters != 0. ||
        session.playerBeforeTerrainChanges.radialVelocityMetersPerSecond != 0. ||
        !areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock) || playerStopped(session)) {
        return false;
    }
    const auto position = session.explorer.chartMeters;
    return runPlayerStep(session) && playerStopped(session) && !session.playerMotionFailed &&
           session.motion.held.forward == 0. && session.playerTerrainHistory.empty() &&
           session.explorer.chartMeters == position && areSimulationClocksEqual(session.motion.confirmed, endpoint);
}

inline bool verifyPlayerTerrainHistory(const simulation::planet::PlanetState& planet) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::time;
    using Action = orbit::DesktopTimeControl::Action;
    PlanetStepWorker worker;
    PlayerMotionWorker playerWorker;
    auto wall = std::make_shared<SurfaceRelief>();
    wall->planetaryCells = buildPlanetarySurfaceRelief(planet.grid);
    for (std::size_t cell = 0; cell < planet.grid->totalCellCount; ++cell) {
        if (planet.grid->cellDirections[cell].coordinateX < 0) {
            wall->planetaryCells->cellColumns[cell] = makeSurfaceVoxelColumn(0.75);
        }
    }
    refreshPlanetarySurfaceReliefBounds(*wall->planetaryCells);

    // Six previously granted intervals face a wall. The seventh publishes the open surface.
    // Vary only the time at which we dispatch and collect the same work.
    constexpr auto period = SDL_NS_PER_SECOND / 128;
    constexpr SimulationClock previous{6. / 128.};
    constexpr SimulationClock paid{7. / 128.};
    double referenceMeters{};
    bool matches = true;
    enum class Dispatch { Serial, InFlight, Batched };
    for (const auto dispatch : {Dispatch::Serial, Dispatch::InFlight, Dispatch::Batched}) {
        PlanetSurfaceSessionState session;
        preparePacingSession(session, worker, playerWorker, planet);
        session.terrain = wall;
        session.explorer.chartMeters = {0.42, 1.};
        session.explorer.yawRadians = 0.;
        session.controls.heldKeys.set(SDL_SCANCODE_A);
        session.motion.held.lateral = -1.;
        session.playerTargetClock = previous;
        applyPlanetTimeControl(session, {Action::Live});
        if (dispatch != Dispatch::Batched) {
            advancePlayerClock(session);
            if (!playerWorker.pending() || (dispatch == Dispatch::Serial && !collectPlayerStep(session))) {
                return false;
            }
        }
        advanceLivePlanetClock(session, session.liveOriginNanoseconds + period);
        session.controls.heldKeys.reset();
        queuePlanetSurfaceMotion(session, session.liveOriginNanoseconds + period, session.explorer);
        applyPlanetTimeControl(session, {Action::Pause});
        if (!drainPlanet(session) || session.terrain == wall || !collectPlayerStep(session)) {
            return false;
        }
        const auto collected = session.motion.confirmed;
        if (!runPlayerStep(session) || !playerStopped(session) || session.playerMotionFailed ||
            !areSimulationClocksEqual(session.motion.confirmed, paid) || session.motion.held.lateral != 0. ||
            !session.motion.inputs.empty()) {
            return false;
        }
        // Project both charts back to the original tangent plane.
        const auto direction = surfaceExplorerDirection(session.explorer, planet.grid->planetRadiusMeters);
        const auto positionMeters = planet.grid->planetRadiusMeters * direction.x / direction.y;
        if (dispatch == Dispatch::Serial) {
            referenceMeters = positionMeters;
        }
        const auto expected = dispatch == Dispatch::Batched ? SimulationClock{} : previous;
        std::printf("[planet-ticks] terrain history: collected %.10g s (expected %.10g s), final east %.12g m "
                    "(serial %.12g m)\n",
                    computeSimulationClockDifferenceSeconds(collected, {}),
                    computeSimulationClockDifferenceSeconds(expected, {}), positionMeters, referenceMeters);
        matches = matches && areSimulationClocksEqual(collected, expected) && positionMeters == referenceMeters;
    }
    const bool exclusive = verifyPlayerRelease(planet, worker, playerWorker);
    const bool delayed = verifyDelayedTerrainRelease(planet, worker, playerWorker);
    if (!exclusive || !delayed) {
        std::fprintf(stderr, "[planet-ticks] Expected both releases at the motion budget, exclusive %d, delayed %d\n",
                     exclusive, delayed);
    }
    return matches && exclusive && delayed;
}

} // namespace derivean::application::test
