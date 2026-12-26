#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfacePlayerCollisionResult {
    glm::dvec3 feetMeters{};
    double verticalMetersPerSecond = 0.0;
    bool onGround = false;
    bool startedOnGround = false;
    double impactSpeedMetersPerSecond = 0.0;
    bool hitCeiling = false;
};

} // namespace derivean::engine::surfaceExplorer
