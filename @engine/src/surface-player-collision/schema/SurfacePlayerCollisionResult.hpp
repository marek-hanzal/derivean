#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollisionResult {
    glm::dvec3 feetMeters;
    double verticalMetersPerSecond;
    bool onGround;
};

} // namespace derivean::engine::surfaceExplorer
