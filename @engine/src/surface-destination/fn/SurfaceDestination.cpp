#include "surface-destination/fn/SurfaceDestination.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

SurfaceExplorer placeSurfaceExplorer(glm::dvec3 unitDirection) noexcept {
    SurfaceExplorer explorer;
    explorer.up = glm::normalize(unitDirection);
    world::Vector3Double east, north;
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
            // A nearby destination uses the already streamed lattice and its occupied columns.
            SurfaceExplorer explorer;
            explorer.east = current.east;
            explorer.up = current.up;
            explorer.south = current.south;
            explorer.chartMeters = chartMeters;
            explorer.surfaceGridOriginCells = current.surfaceGridOriginCells;
            return explorer;
        }
    }
    return placeSurfaceExplorer(unitDirection);
}

glm::dvec3 surfaceExplorerDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto offset = explorer.chartMeters / radiusMeters;
    return glm::normalize(explorer.up + explorer.east * offset.x + explorer.south * offset.y);
}

std::optional<glm::dvec3> pickSurfaceDestination(const camera::CameraState& camera, glm::vec2 normalizedPointer,
                                                 float aspectRatio) noexcept {
    if (camera.orbitalFlatMapEnabled) {
        const auto hit = globe::raycastOrbitalFlatMap(normalizedPointer.x, normalizedPointer.y, aspectRatio,
                                                      camera.orbitalFlatCenterLongitudeRadians,
                                                      camera.orbitalFlatCenterLatitudeRadians, camera.orbitalFlatZoom);
        if (!hit.hasValidHit) {
            return std::nullopt;
        }
        return glm::dvec3{hit.unitDirection.coordinateX, hit.unitDirection.coordinateY, hit.unitDirection.coordinateZ};
    }
    const auto ray =
        camera::computeCameraRayFromNormalizedScreen(camera, aspectRatio, normalizedPointer.x, normalizedPointer.y);
    const glm::dvec3 origin(ray.origin), direction(ray.directionUnit);
    const double forwardDistance = -glm::dot(origin, direction);
    const double discriminant = globe::orbitalGlobeRenderRadius * globe::orbitalGlobeRenderRadius -
                                (glm::dot(origin, origin) - forwardDistance * forwardDistance);
    if (discriminant < 0.0 || forwardDistance <= 0.0) {
        return std::nullopt;
    }
    return glm::normalize(origin + direction * (forwardDistance - std::sqrt(discriminant)));
}

} // namespace derivean::engine::surfaceExplorer
