#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionStage, MotionError> evaluateStage(const world::MatterView& matter,
                                                                    MaterialProvider provider,
                                                                    std::stop_token cancellation,
                                                                    const GravityBatch& gravityBatch = {});
} // namespace derivean::simulation::motion
