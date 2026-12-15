#pragma once
#include "motion-contact/schema/SlidingSurface.hpp"

namespace derivean::simulation::motion {
bool representSection(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, double seconds,
                      ContactConstraint& drift);
void preserveSectionWork(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents, double seconds,
                         const ContactConstraint& initial, const ContactConstraint& finalVelocities,
                         ContactConstraint& drift);
} // namespace derivean::simulation::motion
