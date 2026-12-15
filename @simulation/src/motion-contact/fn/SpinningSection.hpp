#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::optional<SlidingTurn> spinningTurn(const MotionStage& stage, const SlidingSurface& surface,
                                                      world::Vector3Double slip, double uncertainty, double seconds);
void placeSpinningSection(const MotionStage& start, const SlidingSurface& surface, double seconds,
                          ContactConstraint& drift, ContactConstraint& midpoint);
[[nodiscard]] bool clearSpinningPath(const MotionStage& start, const SlidingSurface& surface, double seconds,
                                     const ContactConstraint& drift, const ContactConstraint& midpoint);
} // namespace derivean::simulation::motion
