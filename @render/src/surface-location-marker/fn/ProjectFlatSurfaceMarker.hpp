#pragma once

#include "camera/type/CameraState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec4 projectFlatSurfaceMarker(const engine::camera::CameraState& camera,
    glm::vec2 mapScale, const SurfaceLocationMarker& marker) noexcept {
    const simulation::math::Vector3Double normal{marker.surfaceDirection.x, marker.surfaceDirection.y, marker.surfaceDirection.z};
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(normal);
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double latitude = geographic.latitudeDegrees * radiansPerDegree;
    const double longitudeOffset = std::remainder(geographic.longitudeDegrees * radiansPerDegree -
        camera.orbitalFlatCenterLonRadians, 2.0 * std::numbers::pi);
    const double latitudeOffset = latitude - camera.orbitalFlatCenterLatRadians;

    simulation::math::Vector3Double east, north;
    simulation::sphere::computeGeographicEastNorthTangents(normal, east, north);
    const double eastHeading = glm::dot(marker.tangentHeading, glm::dvec3{east.coordinateX, east.coordinateY, east.coordinateZ});
    const double northHeading = glm::dot(marker.tangentHeading, glm::dvec3{north.coordinateX, north.coordinateY, north.coordinateZ});
    // A degree of longitude spans cos(latitude) times the surface distance of a degree of latitude.
    const auto projectedHeading = glm::normalize(glm::dvec2{eastHeading, northHeading * std::max(std::cos(latitude), 1.0e-5)});
    return {static_cast<float>(longitudeOffset / std::numbers::pi) * mapScale.x,
        static_cast<float>(latitudeOffset / (0.5 * std::numbers::pi)) * mapScale.y,
        static_cast<float>(projectedHeading.x), static_cast<float>(projectedHeading.y)};
}

} // namespace derivean::render::world
