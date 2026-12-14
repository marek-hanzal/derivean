#pragma once
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionGravity.hpp"
#include <cstddef>
#include <expected>
#include <functional>
#include <memory>
#include <stop_token>

namespace derivean::simulation::motion {
// A synchronous, non-nested batch. Complete each index in [0, count) exactly once before returning.
// On failure stop and join all callbacks before throwing. The queue retains no input or output.
using GravityBatch = std::function<void(std::size_t count, const std::function<void(std::size_t)>& evaluate)>;

[[nodiscard]] std::expected<MotionGravity, MotionError> evaluateMotionGravity(
    std::shared_ptr<const world::MaterialFields> fields, std::stop_token cancellation = {});
[[nodiscard]] std::expected<MotionGravity, MotionError> evaluateMotionGravity(
    std::shared_ptr<const world::MaterialFields> fields, std::stop_token cancellation, const GravityBatch& runBatch);
} // namespace derivean::simulation::motion
