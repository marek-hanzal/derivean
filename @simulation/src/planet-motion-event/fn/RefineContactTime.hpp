#pragma once
#include "planet-motion-stage/schema/MotionStage.hpp"
#include "planet-motion/fn/RecoverMotionMaterial.hpp"
#include "planet-motion/schema/MotionContact.hpp"

namespace derivean::simulation::motion {
// Re-evaluate the accelerating chord at its own contact time before S03 cuts the interval.
[[nodiscard]] std::unexpected<MotionError> refineContactTime(const MotionStage& start, std::uint64_t revision,
                                                             const MotionContact& contact, double sweptSeconds,
                                                             MaterialProvider material, std::stop_token cancellation);
} // namespace derivean::simulation::motion
