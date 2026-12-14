#pragma once
#include "matter/fn/MaterialFields.hpp"
#include "planet-motion/schema/MotionError.hpp"

namespace derivean::simulation::motion {
using CornerVectors = std::array<world::Vector3Double, 4>;
[[nodiscard]] std::expected<std::vector<CornerVectors>, MotionError> motionVelocities(
    const world::MaterialFields& fields);
} // namespace derivean::simulation::motion
