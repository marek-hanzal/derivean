#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::predictiveStreaming {

// Canonical evaluated asymmetric velocity- and view-predictive streaming focus for one subsystem and frame.
struct PredictiveStreamingFocus {
    glm::dvec3 observerPositionMeters{0.0, 0.0, 0.0};
    glm::dvec3 focusCenterMeters{0.0, 0.0, 0.0};
    glm::dvec3 leadOffsetMeters{0.0, 0.0, 0.0};
    glm::dvec3 travelAxisUnit{1.0, 0.0, 0.0};
    double speedMetersPerSecond = 0.0;
    double speedStretchFactor = 0.0;
    double baseRadiusMeters = 100.0;
    double safetyBubbleRadiusMeters = 25.0;
    double forwardSemiAxisMeters = 100.0;
    double trailingSemiAxisMeters = 100.0;
    double lateralSemiAxisMeters = 100.0;
    bool directionalActive = false;
};

} // namespace derivean::engine::predictiveStreaming
