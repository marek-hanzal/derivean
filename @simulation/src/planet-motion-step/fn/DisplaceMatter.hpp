#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<std::vector<world::MaterialVolume>, MotionError> displaceMatter(
    const MotionStage& start, std::span<const CornerVectors> velocities, double durationSeconds);
[[nodiscard]] std::expected<world::MatterView, MotionError> movedInventory(
    const MotionStage& start, std::uint64_t revision, std::span<const world::MaterialVolume> extents,
    std::span<const CornerVectors> velocities, std::span<const MotionWork> work);
} // namespace derivean::simulation::motion
