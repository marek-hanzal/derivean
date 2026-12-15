#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<void, MotionError> transportReaction(const MotionStage& start, const MotionStage& middle,
                                                                 const MotionForces& freeForces,
                                                                 const SlidingSurface& surface, double seconds,
                                                                 std::span<CornerVectors> finalVelocities,
                                                                 std::span<CornerVectors> averageVelocities,
                                                                 std::span<const MotionWork> work);
} // namespace derivean::simulation::motion
