#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
// Preserve a resting support as the two incident faces tilt during the pressure kick.
[[nodiscard]] std::expected<void, MotionError> constrainMotionDrift(const MotionStage& start, double durationSeconds,
                                                                    MotionForces& forces,
                                                                    std::stop_token cancellation = {});
} // namespace derivean::simulation::motion
