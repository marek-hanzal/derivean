#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] bool setSlidingTurn(const MotionStage& stage, SlidingSurface& surface, world::Vector3Double slip,
                                  double uncertainty, double durationSeconds);
void constrainTurningPredictor(const MotionStage& stage, const SlidingSurface& surface,
                               std::span<CornerVectors> predictor, double seconds, double uncertainty);
void projectTurningDrift(const SlidingSurface& surface, const std::array<double, 2>& masses, ContactConstraint& drift,
                         bool variation);
} // namespace derivean::simulation::motion
