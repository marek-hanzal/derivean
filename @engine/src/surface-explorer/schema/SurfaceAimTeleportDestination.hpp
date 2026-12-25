#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceAimTeleportDestination {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double hitSurfaceElevationMeters = 0.0;
    double hitSupportElevationMeters = 0.0;
    double targetFeetElevationMeters = 0.0;
    double targetAltitudeMeters = 0.0;
    double rayHitDistanceMeters = 0.0;
    bool requiresLongRangeReanchor = false;
};

} // namespace derivean::engine::surfaceExplorer
