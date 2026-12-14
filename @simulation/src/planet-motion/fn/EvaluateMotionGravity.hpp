#pragma once
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionGravity.hpp"
#include <expected>
#include <memory>
#include <stop_token>

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionGravity, MotionError> evaluateMotionGravity(
    std::shared_ptr<const world::MaterialFields> fields, std::stop_token cancellation = {});
} // namespace derivean::simulation::motion
