#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <expected>
#include <span>
#include <stop_token>

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<void, MotionError> pressureKick(const MotionStage& start, const MotionStage& middle,
                                                            double durationSeconds,
                                                            std::span<CornerVectors> finalVelocities,
                                                            std::span<CornerVectors> averageVelocities,
                                                            std::span<MotionWork> work, std::stop_token cancellation);
} // namespace derivean::simulation::motion
