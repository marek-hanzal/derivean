#include "surface-destination/fn/SurfaceDestination.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"

#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {

SurfaceExplorer placeSurfaceExplorer(glm::dvec3 unitDirection) noexcept {
    SurfaceExplorer explorer;
    explorer.up = glm::normalize(unitDirection);
    simulation::math::Vector3Double east, north;
    simulation::sphere::computeGeographicEastNorthTangents({explorer.up.x, explorer.up.y, explorer.up.z}, east, north);
    explorer.east = {east.coordinateX, east.coordinateY, east.coordinateZ};
    explorer.south = {-north.coordinateX, -north.coordinateY, -north.coordinateZ};
    return explorer;
}

glm::dvec3 surfaceExplorerDirection(const SurfaceExplorer& explorer, double radiusMeters) noexcept {
    const auto offset = explorer.chartMeters / radiusMeters;
    return glm::normalize(explorer.up + explorer.east * offset.x + explorer.south * offset.y);
}

std::optional<glm::dvec3> pickSurfaceDestination(const camera::CameraState& camera, glm::vec2 normalizedPointer, float aspectRatio) noexcept {
    if (camera.orbitalFlatMapEnabled) {
        const auto hit = globe::raycastOrbitalFlatMap(normalizedPointer.x, normalizedPointer.y, aspectRatio,
            camera.orbitalFlatCenterLonRadians, camera.orbitalFlatCenterLatRadians, camera.orbitalFlatZoom);
        if (!hit.hasValidHit) return std::nullopt;
        return glm::dvec3{hit.unitDirection.coordinateX, hit.unitDirection.coordinateY, hit.unitDirection.coordinateZ};
    }
    const auto ray = camera::computeCameraRayFromNormalizedScreen(camera, aspectRatio, normalizedPointer.x, normalizedPointer.y);
    const glm::dvec3 origin(ray.origin), direction(ray.directionUnit);
    const double forwardDistance = -glm::dot(origin, direction);
    const double discriminant = globe::orbitalGlobeRenderRadius * globe::orbitalGlobeRenderRadius -
        (glm::dot(origin, origin) - forwardDistance * forwardDistance);
    if (discriminant < 0.0 || forwardDistance <= 0.0) return std::nullopt;
    return glm::normalize(origin + direction * (forwardDistance - std::sqrt(discriminant)));
}

} // namespace derivean::engine::surfaceExplorer
