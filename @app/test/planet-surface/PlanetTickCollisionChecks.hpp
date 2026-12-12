#pragma once

#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "planet/fn/PlanetState.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <chrono>
#include <cstdio>
#include <glm/geometric.hpp>
#include <thread>

namespace derivean::application::test {

// Neither a capsule supported by an edge nor a player in free fall
// should integrate a year of motion during a manual planetary jump.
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
    const auto& grid = session.planetState.grid;
    const auto& edge = grid->edges.front();
    const auto direction = [](auto point) {
        return glm::dvec3{point.coordinateX, point.coordinateY, point.coordinateZ};
    };
    const auto midpoint = glm::normalize(direction(edge.voronoiStartDirection) + direction(edge.voronoiEndDirection));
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
    constexpr double year = simulation::chronology::secondsPerJulianYear;
    if (readSurfaceExplorerGroundElevationMeters(initial, planetReferenceRadiusMeters, session.terrain.get()) != 0.0 ||
        requestPlanetAdvance(session, year)) {
        return false;
    }
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
    while (session.computing && std::chrono::steady_clock::now() < deadline) {
        pollPlanetStep(session);
        std::this_thread::yield();
    }
    return !session.computing && !session.failed && session.timeline.completedTicks == 1 &&
           session.snapshotRevision == 2 && areSimulationClocksEqual(session.timeline.confirmedClock, {year}) &&
           session.explorer.chartMeters == initial.chartMeters &&
           session.explorer.altitudeMeters == initial.altitudeMeters &&
           session.explorer.radialVelocityMetersPerSecond == initial.radialVelocityMetersPerSecond;
}
} // namespace derivean::application::test
