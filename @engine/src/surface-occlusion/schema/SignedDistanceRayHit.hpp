#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceOcclusion {

// Result of a single sphere-traced ray against the authoritative 3D signed-distance field.
struct SignedDistanceRayHit {
    bool hit = false;
    bool exitedLocalFieldBounds = false;
    double distanceMeters = 0.0;
    glm::dvec3 hitPositionChartMeters{0.0, 0.0, 0.0};
    glm::dvec3 hitNormalChartUnit{0.0, 1.0, 0.0};
    std::uint32_t stepCount = 0U;
};

} // namespace derivean::engine::surfaceOcclusion
