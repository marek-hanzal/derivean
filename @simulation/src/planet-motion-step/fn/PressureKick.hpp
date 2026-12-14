#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion {
void pressureKick(const MotionStage& start, const MotionStage& middle, double durationSeconds,
                  std::span<CornerVectors> finalVelocities, std::span<CornerVectors> averageVelocities,
                  std::span<MotionWork> work);
} // namespace derivean::simulation::motion
