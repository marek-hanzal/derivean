#pragma once
#include "planet-motion/schema/MotionAcceleration.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <cstddef>
#include <vector>

namespace derivean::simulation::motion {
struct MotionReport {
    std::vector<MotionAcceleration> acceleration;
    std::vector<MotionWork> work;
    MotionBalance balance;
    std::size_t substeps = 0;
    std::size_t rejectedSubsteps = 0;
    double elapsedSeconds = 0;
    double shortestSubstepSeconds = 0;
    double longestSubstepSeconds = 0;
    double maximumRelativeError = 0;
};
} // namespace derivean::simulation::motion
