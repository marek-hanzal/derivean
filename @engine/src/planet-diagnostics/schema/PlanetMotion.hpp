#pragma once
#include "planet-diagnostics/schema/MotionMaximum.hpp"

namespace derivean::engine::planetDiagnostics {
struct PlanetMotion {
    MotionMaximum meanVelocityMetersPerSecond;
    MotionMaximum pressureAccelerationMetersPerSecondSquared;
    MotionMaximum gravityAccelerationMetersPerSecondSquared;
    MotionMaximum netAccelerationMetersPerSecondSquared;
};
} // namespace derivean::engine::planetDiagnostics
