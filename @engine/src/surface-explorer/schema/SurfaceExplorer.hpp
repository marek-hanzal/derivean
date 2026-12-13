#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer {
    glm::dvec3 east{1.0, 0.0, 0.0};
    glm::dvec3 up{0.0, 1.0, 0.0};
    glm::dvec3 south{0.0, 0.0, 1.0};
    glm::dvec2 chartMeters{0.0, 0.0};
    glm::uvec2 surfaceGridOriginCells{0U, 0U};
    double yawRadians = 0.45;
    double pitchRadians = -0.035;
    double altitudeMeters = 0.0;
    double radialVelocityMetersPerSecond = 0.0;
    bool flying = false;
    // Altitude is relative to the floor of this column's opening or, on a fresh landing, its top.
    bool insideSurfaceGap = false;
    // Timed commands store yaw in the steering frame. A planet-fixed chart carries the rotation
    // from that frame so even commands already in flight survive a change of chart.
    std::optional<double> terrainChartYawOffsetRadians{};
};

} // namespace derivean::engine::surfaceExplorer
