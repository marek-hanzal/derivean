#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollisionResult {
    glm::dvec3 feetMeters;
    double verticalMetersPerSecond;
};

} // namespace derivean::engine::surfaceExplorer
