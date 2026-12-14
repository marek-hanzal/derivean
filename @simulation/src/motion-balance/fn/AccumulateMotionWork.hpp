#pragma once
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion::detail {
// Fold each accepted drift in physical order and round the compensation into the final receipt only once.
[[nodiscard]] bool accumulateMotionWork(MotionWork& sum, MotionWork& remainder, const MotionWork& work, bool last);
} // namespace derivean::simulation::motion::detail
