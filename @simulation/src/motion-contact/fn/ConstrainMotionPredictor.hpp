#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
// Constrain a private copy of the predictor rates before constructing its swept geometry.
[[nodiscard]] std::expected<void, MotionError> constrainMotionPredictor(const MotionStage& start,
                                                                        std::span<CornerVectors> rates,
                                                                        std::stop_token cancellation,
                                                                        double halfDurationSeconds);
} // namespace derivean::simulation::motion
