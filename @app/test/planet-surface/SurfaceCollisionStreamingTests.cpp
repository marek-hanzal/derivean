#include "SurfaceCollisionStreamingTests.hpp"

#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include <glm/geometric.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>

namespace derivean::application::test {

bool verifySurfaceCollisionStreaming() {
    using namespace engine::surfaceExplorer;
    constexpr double radius = simulation::secularThermal::planetReferenceRadiusMeters;
    constexpr double gravity = simulation::gravity::standardGravityMetersPerSecondSquared;
    const auto flat = makeSurfaceVoxelColumn(0.0);
    const auto cliff = makeSurfaceVoxelColumn(4.0);
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::standardPlanetarySubdivisionLevel, radius);
    const auto& boundary = grid->edges.front();
    const auto vector = [](auto direction) {
        return glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    };
    const auto center = glm::normalize(vector(boundary.voronoiStartDirection) + vector(boundary.voronoiEndDirection));
    const auto east = glm::normalize(vector(grid->cellDirections[boundary.secondCellIndex]) -
                                     vector(grid->cellDirections[boundary.firstCellIndex]));
    SurfaceRelief relief{};
    relief.planetaryCells = buildPlanetarySurfaceRelief(grid);
    relief.planetaryCells->cellColumns[boundary.secondCellIndex] = cliff;
    refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);
    auto explorer = placeSurfaceExplorer(center + (reanchorDistanceMeters + 10.0) * east / radius);
    explorer.east = glm::normalize(east - glm::dot(east, explorer.up) * explorer.up);
    explorer.south = glm::cross(explorer.east, explorer.up);
    explorer.chartMeters.x = -reanchorDistanceMeters - 50.0;
    explorer.flying = true;
    explorer.yawRadians = 0.0;
    explorer.pitchRadians = 0.0;
    SurfacePlayerCollision collision;
    constexpr SurfaceMotion cruise{.lateral = 1.0, .cruiseMetersPerSecond = maximumFlightMetersPerSecond};
    const auto moveEast = [&](double seconds) {
        advanceSurfaceExplorer(collision, explorer, cruise, radius, gravity, 100000.0, seconds, &relief);
    };
    const auto eastOfBoundary = [&] {
        const auto direction =
            surfaceDirectionToWorld(explorer, {explorer.chartMeters.x / radius, 1.0, explorer.chartMeters.y / radius});
        return radius * glm::dot(direction, east);
    };
    moveEast(0.1);
    const bool stoppedBeforeWall = eastOfBoundary() < 0.0 && eastOfBoundary() > -1.0 && explorer.altitudeMeters == 0.0;
    const bool reanchored = explorer.surfaceGridOriginCells != glm::uvec2{};
    moveEast(0.1);
    const bool rebuiltAfterReanchor =
        eastOfBoundary() < 0.0 && eastOfBoundary() > -1.0 && explorer.altitudeMeters == 0.0;
    std::ranges::fill(relief.planetaryCells->cellColumns, flat);
    refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);
    collision.invalidateTerrain();
    moveEast(0.1);
    const bool replacedGeometry = eastOfBoundary() > 190.0 && explorer.altitudeMeters == 0.0;

    // Sample warm 60 Hz flight with incoming collision tiles across varied L=4 planetary cell heights.
    for (std::size_t cellIndex = 0U; cellIndex < relief.planetaryCells->cellColumns.size(); ++cellIndex) {
        relief.planetaryCells->cellColumns[cellIndex].topLayer = static_cast<std::int32_t>(cellIndex % 42U);
    }
    refreshPlanetarySurfaceReliefBounds(*relief.planetaryCells);
    collision.invalidateTerrain();
    explorer.altitudeMeters = 10.0;
    std::array<double, 45> durationsMilliseconds{};
    for (auto& duration : durationsMilliseconds) {
        const auto start = std::chrono::steady_clock::now();
        moveEast(1.0 / 60.0);
        duration = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
    }
    std::ranges::sort(durationsMilliseconds);
    std::printf("[surface-collision] fast wall=%d reanchor=%d wall after reanchor=%d refreshed terrain=%d, "
                "streamed flight median %.3f ms max %.3f ms\n",
                stoppedBeforeWall, reanchored, rebuiltAfterReanchor, replacedGeometry,
                durationsMilliseconds[durationsMilliseconds.size() / 2], durationsMilliseconds.back());
    return stoppedBeforeWall && reanchored && rebuiltAfterReanchor && replacedGeometry;
}

} // namespace derivean::application::test
