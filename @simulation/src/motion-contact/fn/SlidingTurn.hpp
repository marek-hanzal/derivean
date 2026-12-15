#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::optional<SlidingTurn> slidingTurn(const MotionStage& stage, const SlidingSurface& surface,
                                                     world::Vector3Double slip, double uncertainty);
void projectTurningDrift(const SlidingSurface& surface, const std::array<double, 2>& masses, ContactConstraint& drift,
                         bool variation);
} // namespace derivean::simulation::motion
