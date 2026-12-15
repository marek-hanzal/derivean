#pragma once

#include "camera/schema/CameraState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"
#include "world-vector/fn/GeographicTangents.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <numbers>

namespace derivean::render::world {

[[nodiscard]] inline glm::vec4 projectFlatSurfaceMarker(const engine::camera::CameraState& camera, glm::vec2 mapScale,
                                                        const SurfaceLocationMarker& marker) noexcept {
    const simulation::math::Vector3Double normal{marker.surfaceDirection.x, marker.surfaceDirection.y,
                                                 marker.surfaceDirection.z};
    const auto geographic = simulation::sphere::computeGeographicCoordinatesDegrees(normal);
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    const double latitude = geographic.latitudeDegrees * radiansPerDegree;

    double deltaLongitudeDegrees =
        geographic.longitudeDegrees - static_cast<double>(camera.orbitalFlatCenterLongitudeRadians) * degreesPerRadian;
    while (deltaLongitudeDegrees > 180.0) {
        deltaLongitudeDegrees -= 360.0;
    }
    while (deltaLongitudeDegrees < -180.0) {
        deltaLongitudeDegrees += 360.0;
    }
    const double deltaLatitudeDegrees =
        geographic.latitudeDegrees - static_cast<double>(camera.orbitalFlatCenterLatitudeRadians) * degreesPerRadian;
    const glm::vec2 location{
        static_cast<float>((deltaLongitudeDegrees / 180.0) * static_cast<double>(mapScale.x)),
        static_cast<float>((deltaLatitudeDegrees / 90.0) * static_cast<double>(mapScale.y)),
    };

    derivean::world::Vector3Double east{}, north{};
    derivean::world::computeGeographicEastNorthTangents(
        {marker.surfaceDirection.x, marker.surfaceDirection.y, marker.surfaceDirection.z}, east, north);
    const double eastHeading =
        glm::dot(marker.tangentHeading, glm::dvec3{east.coordinateX, east.coordinateY, east.coordinateZ});
    const double northHeading =
        glm::dot(marker.tangentHeading, glm::dvec3{north.coordinateX, north.coordinateY, north.coordinateZ});
    const auto projectedHeading =
        glm::normalize(glm::dvec2{eastHeading, northHeading * std::max(std::cos(latitude), 1.0e-5)});
    return {location, glm::vec2(projectedHeading)};
}

} // namespace derivean::render::world
