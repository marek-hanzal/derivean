#include "globe/fn/RaycastPlanetGlobe.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <glm/geometric.hpp>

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

} // namespace derivean::engine::globe
