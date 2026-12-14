#pragma once
#include "planet-motion-step/schema/MotionStepTrial.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionStepTrial, MotionError> trialMotion(const MotionStage& start, std::uint64_t revision,
                                                                      double durationSeconds, MaterialProvider material,
                                                                      std::stop_token cancellation,
                                                                      double maximumRelativeError);
} // namespace derivean::simulation::motion
