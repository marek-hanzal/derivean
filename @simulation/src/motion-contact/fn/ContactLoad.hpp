#pragma once
#include "motion-contact/fn/ContactConstraints.hpp"
#include "moving-contact/schema/ContactInstant.hpp"

namespace derivean::simulation::motion {
// Interpolate each corner at the event, then evaluate its shape functions at the common contact.
[[nodiscard]] std::expected<std::optional<ContactConstraint>, MotionError> contactLoads(
    std::span<const world::MaterialVolume> start, std::span<const world::MaterialVolume> end,
    const MotionContact& contact, const world::ExactPosition& position, const world::moving::ContactInstant& instant);
} // namespace derivean::simulation::motion
