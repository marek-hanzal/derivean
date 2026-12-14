#pragma once
#include "planet-motion-step/schema/MotionStepTrial.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionLimits.hpp"

namespace derivean::simulation::motion {
// Exactly one step from an immutable evaluateStage result, retained only for this S03 attempt.
[[nodiscard]] std::expected<MotionStepTrial, MotionError> advanceMotionStage(const MotionStage& start,
                                                                             std::uint64_t revision, double seconds,
                                                                             MaterialProvider material,
                                                                             std::stop_token cancellation,
                                                                             MotionLimits limits);
} // namespace derivean::simulation::motion
