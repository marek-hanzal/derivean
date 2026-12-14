#pragma once
#include "planet-diagnostics/schema/MotionMaximum.hpp"

namespace derivean::engine::planetDiagnostics {
struct PlanetMotion {
    MotionMaximum meanVelocityMetersPerSecond;
    MotionMaximum cornerVelocityMetersPerSecond;
    MotionMaximum pressureAccelerationMetersPerSecondSquared;
    MotionMaximum gravityAccelerationMetersPerSecondSquared;
    MotionMaximum resultantAccelerationMetersPerSecondSquared;
};
} // namespace derivean::engine::planetDiagnostics
