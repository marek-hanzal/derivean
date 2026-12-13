#pragma once

#include "PlanetTickTestSteps.hpp"
#include "planet-surface-input/fn/QueuePlanetSurfaceMotion.hpp"

#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet/fn/PlanetState.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::test {

// Neither a capsule supported by an edge nor a player in free fall
// should integrate player motion during a manual planetary jump.
inline bool verifyJumpPreservesPlayer(bool highFall) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::planet;
    using namespace simulation::time;
    PlanetStepWorker worker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.teleport = &teleport;
    session.hasLanded = true;
    session.planetState = initializePlanet().value();
    prepareTickMap(session);
    const auto& grid = session.planetState.grid;
    const auto edge = panelSeam(*grid);
    const auto direction = [](auto point) {
        return glm::dvec3{point.coordinateX, point.coordinateY, point.coordinateZ};
    };
    const auto midpoint = glm::normalize(direction(edge.startDirection) + direction(edge.endDirection));
    const auto east = glm::normalize(direction(grid->cellDirections[edge.secondCellIndex]) -
                                     direction(grid->cellDirections[edge.firstCellIndex]));
    auto terrain = std::make_shared<SurfaceRelief>();
    terrain->planetaryCells = buildPlanetarySurfaceRelief(grid);
    auto& relief = *terrain->planetaryCells;
    relief.cellColumns[edge.secondCellIndex] = makeSurfaceVoxelColumn(surfaceVoxelHeightMeters);
    refreshPlanetarySurfaceReliefBounds(relief);
    session.terrain = std::move(terrain);
    session.explorer = placeSurfaceExplorer(midpoint);
    session.explorer.east = east;
    session.explorer.south = glm::cross(east, session.explorer.up);
    session.explorer.chartMeters.x = -0.10;
    session.explorer.altitudeMeters = highFall ? 10'000.0 : surfaceVoxelHeightMeters;
    const auto initial = session.explorer;
    // A quarter second would visibly change the airborne explorer if the jump ran collision physics.
    constexpr double jumpSeconds = 0.25;
    if (readSurfaceExplorerGroundElevationMeters(initial, grid->planetRadiusMeters, session.terrain.get()) != 0.0 ||
        requestPlanetAdvance(session, jumpSeconds)) {
        return false;
    }
    return drainPlanet(session) && session.timeline.completedTicks == 1 && session.snapshotRevision == 2 &&
           areSimulationClocksEqual(session.timeline.confirmedClock, {jumpSeconds}) &&
           // First publication of detailed terrain can replace the temporary chart.
           // Allow a few binary64 ulps at the planet radius for the basis change.
           glm::length(surfaceExplorerDirection(session.explorer, grid->planetRadiusMeters) -
                       surfaceExplorerDirection(initial, grid->planetRadiusMeters)) *
                   grid->planetRadiusMeters <
               1.e-8 &&
           session.explorer.altitudeMeters == initial.altitudeMeters &&
           session.explorer.radialVelocityMetersPerSecond == initial.radialVelocityMetersPerSecond;
}

inline bool verifyResetLocation() {
    using namespace engine::surfaceExplorer;
    PlanetStepWorker worker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.planetWorker = &worker;
    session.teleport = &teleport;
    session.planetState = simulation::planet::initializePlanet().value();
    session.explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    session.explorer.chartMeters = {4000.0, -750.0};
    const auto offset = session.explorer.chartMeters;
    const auto direction = surfaceExplorerDirection(session.explorer, session.planetState.grid->planetRadiusMeters);
    if (!resetPlanetToOrigin(session, session.planetState.configuration, false) ||
        session.explorer.chartMeters != offset) {
        return false;
    }
    const double originalRadius = session.planetState.grid->planetRadiusMeters;
    for (double altitudeMeters : {0.0, 1250.5}) {
        session.explorer.altitudeMeters = altitudeMeters;
        session.explorer.flying = altitudeMeters > 0.0;
        for (auto seed : {47U, 42U}) {
            if (!resetPlanetToOrigin(session, {.seed = seed}, false)) {
                return false;
            }
            const double radius = session.planetState.grid->planetRadiusMeters;
            const double displacement =
                radius * glm::length(surfaceExplorerDirection(session.explorer, radius) - direction);
            const bool expectedSize = radius == originalRadius && session.planetState.configuration.seed == seed &&
                                      session.terrain->planetaryCells &&
                                      session.terrain->planetaryCells->grid == session.planetState.grid &&
                                      session.explorer.chartMeters == offset;
            if (!expectedSize || !(displacement < 1.0e-7) || session.explorer.altitudeMeters != altitudeMeters ||
                session.explorer.flying != (altitudeMeters > 0.0) || !surfaceObserverMatchesGrid(session)) {
                std::fprintf(stderr,
                             "[planet-ticks] Seed %u moved the player by %.9g m (expected < 1e-7 m), "
                             "altitude %.9g m (expected %.9g m)\n",
                             seed, displacement, session.explorer.altitudeMeters, altitudeMeters);
                return false;
            }
        }
    }
    return true;
}

inline bool verifySurfaceFreeFall() {
    PlayerMotionWorker worker;
    const auto check = [&](double radiusMeters, double expectedMetersPerSecond) {
        PlanetSurfaceSessionState session;
        session.playerWorker = &worker;
        session.planetState.grid = playerTestGrid(radiusMeters);
        session.explorer.altitudeMeters = 5.0;
        session.hasLanded = true;
        session.playerTargetClock = {0.25};
        if (!runPlayerStep(session)) {
            return false;
        }
        // The worker integrates vertical velocity as doubles across 32 steps, without ground contact.
        constexpr double toleranceMetersPerSecond = 1.0e-12;
        const double actualMetersPerSecond = session.explorer.radialVelocityMetersPerSecond;
        if (std::abs(actualMetersPerSecond - expectedMetersPerSecond) <= toleranceMetersPerSecond) {
            return true;
        }
        std::fprintf(stderr,
                     "[planet-ticks] Fall at radius %.0f m gave %.15g m/s, expected %.15g m/s within %.1e m/s\n",
                     radiusMeters, actualMetersPerSecond, expectedMetersPerSecond, toleranceMetersPerSecond);
        return false;
    };
    // Decimal reference for -G M (0.25 s) / R², CODATA 2018 and the orbit's 5.9722e24 kg.
    return check(6'400'000.0, -2.432876859130859375) && check(6'828'000.0, -2.1374356596292395385);
}

inline bool verifyPlacementDuringMotion() {
    PlayerMotionWorker worker;
    PlanetSurfaceSessionState session;
    session.playerWorker = &worker;
    session.planetState.grid = playerTestGrid();
    session.hasLanded = true;
    session.controls.lookCaptured = true;
    session.runningClock = true;
    constexpr auto interval = SDL_NS_PER_SECOND / 10;
    for (unsigned index = 0; index < 2; ++index) {
        const auto start = index * interval;
        session.controls.heldKeys.set(SDL_SCANCODE_W);
        queuePlanetSurfaceMotion(session, start, session.explorer);
        session.controls.heldKeys.reset();
        queuePlanetSurfaceMotion(session, start + interval, session.explorer);
        session.playerTargetClock = {static_cast<double>(start + interval) / SDL_NS_PER_SECOND};
        session.liveOriginNanoseconds = start + interval;
        advancePlayerClock(session);
        // The first placement is at the same coordinates. A comparison of
        // positions alone must not allow the old flight or walk to commit.
        session.explorer.chartMeters.x = 50.0 * index;
        const auto destination = session.explorer.chartMeters;
        placePlayerAtCurrentTime(session);
        if (!collectPlayerStep(session)) {
            return false;
        }
        advancePlayerClock(session);
        if (worker.pending() || session.explorer.chartMeters != destination || !session.motion.inputs.empty() ||
            !simulation::time::areSimulationClocksEqual(session.motion.confirmed, session.playerTargetClock)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
