#pragma once
#include <cstddef>
#include <limits>

namespace derivean::simulation::motion {
struct MotionLimits {
    double maximumSubstepSeconds = std::numeric_limits<double>::infinity();
    double maximumRelativeError = 0.001;
    std::size_t maximumSubsteps = 4096;
};
} // namespace derivean::simulation::motion
