#pragma once
#include "motion-contact/schema/ContactPatch.hpp"
#include "motion-contact/schema/SlidingSurface.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::optional<OpeningFace> openingFace(const ContactPatch& patch, const SlidingSurface& surface,
                                                     std::span<const CornerVectors> velocities, double uncertainty);
[[nodiscard]] std::optional<std::array<OpeningFace, 2>> openingPoint(const ContactPatch& patch,
                                                                     const SlidingSurface& surface,
                                                                     std::span<const CornerVectors> velocities,
                                                                     double uncertainty);
[[nodiscard]] bool loadsOpeningCorner(const SlidingSurface& surface, const ContactConstraint& row);
void preserveOpeningVolume(const SlidingSurface& surface, std::span<const world::MaterialVolume> extents,
                           const ContactConstraint& initial, ContactConstraint& predicted);
[[nodiscard]] bool continueOpeningEdge(const ContactPatch& patch, SlidingSurface& surface,
                                       std::span<const world::MaterialVolume> extents,
                                       std::span<const CornerVectors> velocities);
} // namespace derivean::simulation::motion
