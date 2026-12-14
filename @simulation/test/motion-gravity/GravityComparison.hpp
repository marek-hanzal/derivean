#pragma once
#include <cstddef>

namespace derivean::simulation::test::motionGravityStudy {
struct GravityComparison {
    double relativeEnergy{};
    double maximumRelativeForce{};
    double maximumScaledTorque{};
    double maximumAccelerationMetersPerSecondSquared{};
    double maximumRelativeSelfEnergy{};
    std::size_t unscaledVolumes{};
    double maximumUnscaledForceNewtons{};
    double maximumUnscaledTorqueNewtonMeters{};
};
} // namespace derivean::simulation::test::motionGravityStudy
