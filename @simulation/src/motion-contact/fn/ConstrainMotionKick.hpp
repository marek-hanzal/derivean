#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
// After the corner kick and before evaluating pressure and gravity work on the actual drift.
[[nodiscard]] std::expected<void, MotionError> constrainMotionKick(const MotionStage& start, const MotionStage& middle,
                                                                   double durationSeconds,
                                                                   std::span<CornerVectors> finalVelocities,
                                                                   std::span<CornerVectors> averageVelocities,
                                                                   std::span<MotionWork> work,
                                                                   std::stop_token cancellation);
} // namespace derivean::simulation::motion
