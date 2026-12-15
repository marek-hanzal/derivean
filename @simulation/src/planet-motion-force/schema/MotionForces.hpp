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
    // Stage-local supports where a unilateral reaction changed the unconstrained acceleration.
    std::vector<std::size_t> reactionPoints{};
};
} // namespace derivean::simulation::motion
