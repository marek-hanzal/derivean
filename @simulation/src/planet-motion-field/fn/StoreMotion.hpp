#pragma once
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/fn/TransferMotion.hpp"
#include "planet-motion/schema/MotionWork.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<world::MatterView, MotionError> storeMotion(
    const world::MaterialFields& previous, std::uint64_t revision, std::span<const world::MaterialVolume> extents,
    std::span<const CornerVectors> velocities, std::span<const MotionWork> work, world::SpatialLayout layout);
} // namespace derivean::simulation::motion
