#pragma once
#include "motion-reference/SphereTrajectory.hpp"

namespace derivean::simulation::test::motionReference {
struct SphereProfile {
    double displacementErrorMeters = 0;
    double velocityErrorMetersPerSecond = 0;
    double relativePressureError = 0;
    double deformationMeters = 0;
    double centralSpeedMetersPerSecond = 0;
    double transverseSpeedMetersPerSecond = 0;
    double absoluteSurfaceErrorMeters = 0;
    double boundaryPressurePascals = 0;
    double signedBoundaryPressureError = 0;
};

SphereProfile measureProfile(const SphereSample& initial, const SphereSample& sample, const SphereInventory& inventory);
} // namespace derivean::simulation::test::motionReference
