#pragma once
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionError.hpp"
#include "planet-motion/schema/MotionLimits.hpp"
#include "planet-motion/schema/MotionResult.hpp"
#include <cstdint>
#include <expected>
#include <stop_token>

namespace derivean::simulation::motion {
// Private candidate only. A zero duration evaluates the committed field without moving matter.
[[nodiscard]] std::expected<MotionResult, MotionError> advanceMotion(const world::MatterView& start,
                                                                     std::uint64_t revision, double durationSeconds,
                                                                     MaterialProvider material = recoverMotionMaterial,
                                                                     std::stop_token cancellation = {},
                                                                     MotionLimits limits = {});
} // namespace derivean::simulation::motion
