#pragma once
#include "planet-motion/schema/MotionError.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
// Read and write the actual corner degrees of freedom without applying any physical evolution.
[[nodiscard]] std::expected<world::MatterView, MotionError> transferMotion(const world::MatterView& start);
} // namespace derivean::simulation::motion
