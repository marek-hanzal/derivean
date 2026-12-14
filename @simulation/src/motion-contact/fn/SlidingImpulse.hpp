#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"

namespace derivean::simulation::motion {
// Velocities are local to the two isolated owners. An empty value releases the planar constraint.
[[nodiscard]] std::expected<std::optional<world::Vector3Double>, MotionError> slidingImpulse(
    const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, std::span<const double> masses,
    double durationSeconds, const ContactConstraint& drift, ContactConstraint& velocities);
} // namespace derivean::simulation::motion
