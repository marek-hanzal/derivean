#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <span>
#include <utility>

namespace derivean::simulation::motion {
using LocatedValue = std::pair<double, std::size_t>;
[[nodiscard]] LocatedValue stableDuration(const MotionStage& stage);
[[nodiscard]] LocatedValue motionError(const MotionStage& start, const MotionStage& middle, const MotionStage& end,
                                       double durationSeconds, std::span<const MotionWork> work);
} // namespace derivean::simulation::motion
