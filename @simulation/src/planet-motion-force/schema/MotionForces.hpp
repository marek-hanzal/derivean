#pragma once
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionAcceleration.hpp"

namespace derivean::simulation::motion {
struct MotionForces {
    std::vector<CornerVectors> pressureNewtons;
    std::vector<CornerVectors> accelerationMetersPerSecondSquared;
    std::vector<MotionAcceleration> averages;
};
} // namespace derivean::simulation::motion
