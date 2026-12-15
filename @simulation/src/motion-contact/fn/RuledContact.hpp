#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"
#include "planet-motion-stage/schema/MotionStage.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::optional<SlidingTurn> ruledContact(const MotionStage& stage, const SlidingSurface& surface,
                                                      world::Vector3Double slip, double uncertainty, double variation);
} // namespace derivean::simulation::motion
