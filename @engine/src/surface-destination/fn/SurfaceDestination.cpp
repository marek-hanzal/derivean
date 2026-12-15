#include "surface-destination/fn/SurfaceDestination.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

SurfaceExplorer placeSurfaceExplorer(glm::dvec3 unitDirection) noexcept {
    SurfaceExplorer explorer;
    explorer.up = glm::normalize(unitDirection);
    world::Vector3Double east{}, north{};
    world::computeGeographicEastNorthTangents({explorer.up.x, explorer.up.y, explorer.up.z}, east, north);
    explorer.east = {east.coordinateX, east.coordinateY, east.coordinateZ};
    explorer.south = {-north.coordinateX, -north.coordinateY, -north.coordinateZ};
    return explorer;
}

SurfaceExplorer relocateSurfaceExplorer(const SurfaceExplorer& current, glm::dvec3 unitDirection,
                                        double radiusMeters) noexcept {
    if (current.terrainChartYawOffsetRadians) {
        return relocateOnTerrainChart(current, unitDirection, radiusMeters);
    }
    const double up = glm::dot(unitDirection, current.up);
    if (up > 0.0) {
        const auto chartMeters = (radiusMeters / up) * glm::dvec2(glm::dot(unitDirection, current.east),
                                                                  glm::dot(unitDirection, current.south));
        if (glm::dot(chartMeters, chartMeters) < reanchorDistanceMeters * reanchorDistanceMeters) {
            SurfaceExplorer explorer;
            explorer.east = current.east;
            explorer.up = current.up;
            explorer.south = current.south;
            explorer.chartMeters = chartMeters;
            explorer.surfaceGridOriginCells = current.surfaceGridOriginCells;
            explorer.yawRadians = current.yawRadians;
            explorer.pitchRadians = current.pitchRadians;
            explorer.flying = current.flying;
            return explorer;
        }
    }
    auto placed = placeSurfaceExplorer(unitDirection);
    placed.yawRadians = current.yawRadians;
    placed.pitchRadians = current.pitchRadians;
    placed.flying = current.flying;
    return placed;
}

glm::dvec3 surfaceExplorerDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto offset = explorer.chartMeters / radiusMeters;
    return glm::normalize(explorer.up + explorer.east * offset.x + explorer.south * offset.y);
}

} // namespace derivean::engine::surfaceExplorer
