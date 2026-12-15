#pragma once
#include <cstddef>
#include <limits>

namespace derivean::simulation::motion {
struct MotionLimits {
    double maximumSubstepSeconds = std::numeric_limits<double>::infinity();
    // Local time integration error in impulse, displacement and pressure work (docs/motion-law.md).
    double maximumRelativeError = 0.001;
    std::size_t maximumSubsteps = 4096;
};
} // namespace derivean::simulation::motion
