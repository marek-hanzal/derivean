#pragma once
#include "planet-motion/schema/MotionError.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<world::SpatialLayout, MotionError> motionLayout(
    std::span<const world::MaterialVolume> volumes);
} // namespace derivean::simulation::motion
