#include "globe/fn/RaycastPlanetGlobe.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "math/type/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::globe {

glm::vec2 computeOrbitalFlatMapScale(
    float viewportAspectRatio,
    float flatZoom
) noexcept {
    const float effectiveAspect = std::max(viewportAspectRatio, 0.25f);
    const float clampedZoom = std::clamp(flatZoom, 1.0f, 8.0f);
    const float baseHalfHeight = std::min(0.84f, 0.92f * effectiveAspect * 0.5f);
    const float scaleY = baseHalfHeight * clampedZoom;
    const float scaleX = scaleY * 2.0f / effectiveAspect;
    return glm::vec2{scaleX, scaleY};
}

float clampOrbitalFlatMapCenterLatitude(
    float centerLatitudeRadians,
    float verticalProjectionScale
) noexcept {
    constexpr float poleLatitudeRadians = std::numbers::pi_v<float> * 0.5f;
    // One viewport half-height spans the inverse projection scale in fractions of a pole latitude.
    const float maximumCenterLatitudeRadians =
        poleLatitudeRadians * (1.0f - 1.0f / std::max(verticalProjectionScale, 1.0f));
    return std::clamp(centerLatitudeRadians, -maximumCenterLatitudeRadians, maximumCenterLatitudeRadians);
}

GlobeRaycastHit raycastOrbitalFlatMap(
    float normalizedScreenX,
    float normalizedScreenY,
    float viewportAspectRatio,
    float flatCenterLongitudeRadians,
    float flatCenterLatitudeRadians,
    float flatZoom
) noexcept {
    const bool pointerInsideViewport =
        normalizedScreenX >= 0.0f && normalizedScreenX < 1.0f &&
        normalizedScreenY >= 0.0f && normalizedScreenY < 1.0f;
    if (!pointerInsideViewport) {
        return GlobeRaycastHit{};
    }

    constexpr double piDouble = std::numbers::pi;
    constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
    const double normalizedDeviceCoordinateX = static_cast<double>(normalizedScreenX) * 2.0 - 1.0;
    const double normalizedDeviceCoordinateY = 1.0 - static_cast<double>(normalizedScreenY) * 2.0;
    const glm::vec2 mapScale = computeOrbitalFlatMapScale(viewportAspectRatio, flatZoom);
    const double relativeEastLongitudeRadians =
        (normalizedDeviceCoordinateX / static_cast<double>(std::max(mapScale.x, 1.0e-5f))) * piDouble;
    const double latitudeRadians =
        (normalizedDeviceCoordinateY / static_cast<double>(std::max(mapScale.y, 1.0e-5f))) * (piDouble * 0.5) +
        static_cast<double>(flatCenterLatitudeRadians);
    if (std::abs(relativeEastLongitudeRadians) > piDouble || std::abs(latitudeRadians) > piDouble * 0.5) {
        return GlobeRaycastHit{};
    }
    const double eastLongitudeRadians = std::remainder(
        relativeEastLongitudeRadians + static_cast<double>(flatCenterLongitudeRadians),
        2.0 * piDouble
    );
    // Delegate to the single canonical East-positive ECEF geographic conversion in @simulation.
    const simulation::math::Vector3Double rawDirection = simulation::sphere::computeDirectionFromGeographicDegrees(
        latitudeRadians * radiansToDegrees,
        eastLongitudeRadians * radiansToDegrees
    );
    return GlobeRaycastHit{
        true,
        simulation::math::normalizeVector(rawDirection),
    };
}

} // namespace derivean::engine::globe
