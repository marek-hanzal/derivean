#pragma once
#include <cstddef>
#include <limits>

namespace derivean::simulation::motion {
struct MotionLimits {
    double maximumSubstepSeconds = std::numeric_limits<double>::infinity();
    // Local time integration error in impulse, displacement and pressure work (docs/motion-law.md).
    // For smooth motion, PressureChange limits the estimated split difference to
    // 10 × this tolerance × the body’s maximum absolute pressure change + 0.1 Pa.
    double maximumRelativeError = 0.001;
    std::size_t maximumSubsteps = 4096;
};
} // namespace derivean::simulation::motion
