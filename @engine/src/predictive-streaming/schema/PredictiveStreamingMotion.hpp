#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::predictiveStreaming {

// Chart-space motion hint for velocity- and view-predictive streaming:
// X = chart east (meters / m/s), Y = radial elevation (meters / m/s), Z = chart south (meters / m/s).
struct PredictiveStreamingMotion {
    glm::dvec3 velocityMetersPerSecond{0.0, 0.0, 0.0};
    glm::dvec3 forwardDirectionUnit{0.0, 0.0, -1.0};
    bool hasForwardDirection = false;
};

} // namespace derivean::engine::predictiveStreaming
