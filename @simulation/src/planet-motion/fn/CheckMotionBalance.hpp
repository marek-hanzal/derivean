#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include <expected>
#include <span>

namespace derivean::simulation::motion {
// Both mechanics retain the exact endpoint fields. Check each accepted drift and the entire interval.
[[nodiscard]] std::expected<MotionBalance, MotionError> checkMotionBalance(const gravity::GravityMechanics& start,
                                                                           const gravity::GravityMechanics& end,
                                                                           double durationSeconds,
                                                                           std::span<const MotionWork> work);
} // namespace derivean::simulation::motion
