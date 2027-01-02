#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceAcoustics {

// Single directional early-reflection tap derived from 3D signed-distance surface hits or image-source mirroring.
struct AcousticEarlyReflectionTap {
    glm::dvec3 reflectionPointChartMeters{0.0, 0.0, 0.0};
    glm::dvec3 reflectionNormalChartUnit{0.0, 1.0, 0.0};
    // Arrival direction unit vector expressed in the listener's local (right, up, forward) ear basis.
    glm::dvec3 arrivalDirectionListenerUnit{0.0, 0.0, 1.0};
    double pathLengthMeters = 0.0;
    double delaySeconds = 0.0;
    double lowFrequencyGain = 0.0;
    double highFrequencyGain = 0.0;
    double stereoPan = 0.0;
    bool valid = false;
};

} // namespace derivean::engine::surfaceAcoustics
