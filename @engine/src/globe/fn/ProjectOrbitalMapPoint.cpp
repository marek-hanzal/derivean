#include "globe/fn/ProjectOrbitalMapPoint.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "globe/fn/RaycastPlanetGlobe.hpp"

#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::globe {

glm::vec2 projectFlatMapPoint(const camera::CameraState& camera, glm::vec2 mapScale,
                              glm::dvec3 unitDirection) noexcept {
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({unitDirection.x, unitDirection.y, unitDirection.z});
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    const double longitudeOffset =
        std::remainder(geographic.longitudeDegrees * radiansPerDegree - camera.orbitalFlatCenterLongitudeRadians,
                       2.0 * std::numbers::pi);
    const double latitudeOffset =
        geographic.latitudeDegrees * radiansPerDegree - camera.orbitalFlatCenterLatitudeRadians;
    return {static_cast<float>(longitudeOffset / std::numbers::pi) * mapScale.x,
            static_cast<float>(latitudeOffset / (0.5 * std::numbers::pi)) * mapScale.y};
}

std::optional<glm::vec2> projectOrbitalMapPoint(const camera::CameraState& camera, float aspectRatio,
                                                glm::dvec3 unitDirection) noexcept {
    glm::vec2 projected;
    if (camera.orbitalFlatMapEnabled) {
        projected =
            projectFlatMapPoint(camera, computeOrbitalFlatMapScale(aspectRatio, camera.orbitalFlatZoom), unitDirection);
    } else {
        const auto observer = glm::dvec3(camera::computeActiveCameraPosition(camera));
        if (glm::dot(observer, unitDirection) <= orbitalGlobeRenderRadius) {
            return std::nullopt;
        }
        const auto projection = camera::computeReversedZProjectionMatrix(camera.verticalFieldOfViewRadians, aspectRatio,
                                                                         orbitalGlobeNearPlaneDistanceUnits, 100.0f);
        const auto point = projection * camera::computeCameraViewMatrix(camera) *
                           glm::vec4(glm::vec3(unitDirection) * orbitalGlobeRenderRadius, 1.0f);
        if (point.w <= 0.0f) {
            return std::nullopt;
        }
        projected = glm::vec2(point) / point.w;
    }
    if (std::abs(projected.x) > 1.0f || std::abs(projected.y) > 1.0f) {
        return std::nullopt;
    }
    return glm::vec2(0.5f + 0.5f * projected.x, 0.5f - 0.5f * projected.y);
}

} // namespace derivean::engine::globe
