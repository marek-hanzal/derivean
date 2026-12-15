#pragma once
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionResult.hpp"

namespace derivean::simulation::motion {
// Read a single boundary. No successor revision, duration or step budget exists here.
[[nodiscard]] std::expected<MotionResult, MotionError> evaluateMotion(const world::MatterView& matter,
                                                                      MaterialProvider material = recoverMotionMaterial,
                                                                      std::stop_token cancellation = {},
                                                                      const GravityBatch& gravityBatch = {});
} // namespace derivean::simulation::motion
