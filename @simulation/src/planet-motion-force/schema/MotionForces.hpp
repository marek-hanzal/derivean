#pragma once
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionAcceleration.hpp"

namespace derivean::simulation::motion {
struct MotionForces {
    std::vector<CornerVectors> pressureNewtons;
    std::vector<CornerVectors> accelerationMetersPerSecondSquared;
    std::vector<MotionAcceleration> averages;
    // The local weight for the S07 corner check comes from this same mass solve.
    std::vector<CornerVectors> gravityMetersPerSecondSquared;
};
} // namespace derivean::simulation::motion
