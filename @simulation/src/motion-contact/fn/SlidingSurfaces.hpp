#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
[[nodiscard]] bool completeSlidingStage(const MotionStage& stage);
[[nodiscard]] std::expected<std::vector<SlidingSurface>, MotionError> slidingSurfaces(const MotionStage& stage,
                                                                                      std::stop_token cancellation,
                                                                                      double durationSeconds);
void projectDrift(const SlidingSurface& surface, std::span<const double> masses, ContactConstraint& drift);
} // namespace derivean::simulation::motion
