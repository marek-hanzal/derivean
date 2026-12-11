#pragma once

#include "planet-surface/fn/AdvancePlanetSurfaceTimeline.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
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

// A capsule can be supported above the center column. Also exercise a
// non-settling interval independently of Jolt's particular edge response.
inline bool verifyBoundedPlanetTick(bool highFall) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::secularThermal;
    using namespace simulation::time;
    SurfacePlayerCollision collision;
    SurfaceCoolingWorker worker;
    SurfaceTeleport teleport;
    PlanetSurfaceSessionState session;
    session.coolingWorker = &worker;
    session.collision = &collision;
    session.teleport = &teleport;
    session.hasLanded = true;
    session.orbitConfiguration = simulation::astronomy::makePostImpactOrbitConfiguration();
    session.secularThermalState = initializeSecularThermalPlanet({});
    const auto& grid = session.secularThermalState.grid;
    const auto& edge = grid->edges.front();
    const auto direction = [](auto point) {
        return glm::dvec3{point.coordinateX, point.coordinateY, point.coordinateZ};
    };
    const auto midpoint = glm::normalize(direction(edge.voronoiStartDirection) + direction(edge.voronoiEndDirection));
    const auto east = glm::normalize(direction(grid->cellDirections[edge.secondCellIndex]) -
                                     direction(grid->cellDirections[edge.firstCellIndex]));
    session.terrain.planetaryCells = buildPlanetarySurfaceRelief(grid);
    auto& relief = *session.terrain.planetaryCells;
    relief.cellColumns[edge.secondCellIndex] = makeSurfaceVoxelColumn(surfaceVoxelHeightMeters);
    refreshPlanetarySurfaceReliefBounds(relief);
    session.explorer = placeSurfaceExplorer(midpoint);
    session.explorer.east = east;
    session.explorer.south = glm::cross(east, session.explorer.up);
    session.explorer.chartMeters.x = -0.10;
    session.explorer.altitudeMeters = highFall ? 10'000.0 : surfaceVoxelHeightMeters;
    const auto initial = session.explorer;
    constexpr double year = simulation::chronology::secondsPerJulianYear;
    if (readSurfaceExplorerGroundElevationMeters(initial, planetReferenceRadiusMeters, &session.terrain) != 0.0 ||
        requestPlanetAdvance(session, year)) {
        return false;
    }
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    int movementWakes = 0;
    while (session.computing && movementWakes < 257 && std::chrono::steady_clock::now() < deadline) {
        pollPlanetCoolingWorker(session);
        if (session.pendingPublication || !session.computing) {
            ++movementWakes;
        } else {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
    }
    std::printf("[planet-ticks] altitude %.3f m, wakes %d, committed %llu, rejected %d\n", initial.altitudeMeters,
                movementWakes, static_cast<unsigned long long>(session.timeline.completedTicks), session.failed);
    if (session.computing || movementWakes > 256 || session.pendingMotion || session.pendingPublication) {
        return false;
    }
    if (!session.failed) {
        return !highFall && session.timeline.completedTicks == 1 && session.snapshotRevision == 2 &&
               areSimulationClocksEqual(session.timeline.confirmedClock, {year});
    }
    return movementWakes == 256 && session.timeline.acceptedTicks == 0 && session.timeline.completedTicks == 0 &&
           session.snapshotRevision == 1 && areSimulationClocksEqual(session.timeline.targetClock, {}) &&
           areSimulationClocksEqual(session.timeline.confirmedClock, {}) &&
           session.explorer.chartMeters == initial.chartMeters &&
           session.explorer.altitudeMeters == initial.altitudeMeters &&
           session.explorer.radialVelocityMetersPerSecond == 0.0 && session.secularThermalState.elapsedSeconds == 0.0;
}

} // namespace derivean::application::test
