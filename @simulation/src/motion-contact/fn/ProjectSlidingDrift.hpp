#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"

namespace derivean::simulation::motion {
// The two owners have separate work and moment rows. Contact is their only coupling.
[[nodiscard]] std::optional<ContactConstraint> projectSlidingDrift(const SlidingSurface& surface,
                                                                   std::span<const double> masses,
                                                                   const ContactConstraint& initial,
                                                                   const ContactConstraint& unconstrained,
                                                                   const ContactConstraint& finalVelocities,
                                                                   const ContactConstraint& predicted);
} // namespace derivean::simulation::motion
