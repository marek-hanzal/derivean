#include "globe/fn/RaycastPlanetGlobe.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::globe {

GlobeRaycastHit raycastOrbitalGlobe(
    const glm::vec3& rayOrigin,
    const glm::vec3& rayDirectionUnit,
    float globeRadius
) noexcept {
    const float projection = glm::dot(rayOrigin, rayDirectionUnit);
    const float constantTerm = glm::dot(rayOrigin, rayOrigin) - globeRadius * globeRadius;
    const float discriminant = projection * projection - constantTerm;
    if (discriminant < 0.0f) {
        return GlobeRaycastHit{};
    }

    const float hitDistance = -projection - std::sqrt(discriminant);
    if (hitDistance <= 0.0f) {
        return GlobeRaycastHit{};
    }

    const glm::vec3 hitPoint = rayOrigin + rayDirectionUnit * hitDistance;
    const simulation::math::Vector3Double rawDirection{
        static_cast<double>(hitPoint.x),
        static_cast<double>(hitPoint.y),
        static_cast<double>(hitPoint.z),
    };
    return GlobeRaycastHit{
        true,
        simulation::math::normalizeVector(rawDirection),
    };
}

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

GlobeRaycastHit raycastOrbitalFlatMap(
    float normalizedScreenX,
    float normalizedScreenY,
    float viewportAspectRatio,
    float flatCenterLonRadians,
    float flatCenterLatRadians,
    float flatZoom
) noexcept {
    constexpr float kPi = static_cast<float>(std::numbers::pi);
    const float ndcX = normalizedScreenX * 2.0f - 1.0f;
    const float ndcY = 1.0f - normalizedScreenY * 2.0f;
    const glm::vec2 scale = computeOrbitalFlatMapScale(viewportAspectRatio, flatZoom);
    const float relEastLon = (ndcX / std::max(scale.x, 1.0e-5f)) * kPi;
    const float lat = (ndcY / std::max(scale.y, 1.0e-5f)) * (kPi * 0.5f) + flatCenterLatRadians;
    if (std::abs(relEastLon) > kPi || std::abs(lat) > kPi * 0.5f) {
        return GlobeRaycastHit{};
    }
    const double eastLon = std::remainder(static_cast<double>(relEastLon + flatCenterLonRadians), 2.0 * std::numbers::pi);
    const double dLat = static_cast<double>(lat);
    const double cosLat = std::cos(dLat);
    // Reboot ECEF convention: +Y is North Pole (lat = asin(y)), East-positive lon = atan2(-z, x).
    const simulation::math::Vector3Double rawDir{
        cosLat * std::cos(eastLon),
        std::sin(dLat),
        -cosLat * std::sin(eastLon),
    };
    return GlobeRaycastHit{
        true,
        simulation::math::normalizeVector(rawDir),
    };
}

} // namespace derivean::engine::globe
