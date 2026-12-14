#pragma once
#include "moving-contact/schema/ContactInstant.hpp"
#include "planet-motion/fn/MotionVelocities.hpp"

namespace derivean::simulation::motion {
// Interpolate each corner at the event, then evaluate its shape functions at the common contact.
[[nodiscard]] std::expected<std::optional<CornerVectors>, std::string> contactLoad(
    const world::MaterialVolume& start, const world::MaterialVolume& end, const world::ExactPosition& position,
    const world::moving::ContactInstant& instant, bool second);
} // namespace derivean::simulation::motion
