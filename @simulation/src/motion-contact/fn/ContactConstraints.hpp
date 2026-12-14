#pragma once
#include "planet-motion/fn/MotionVelocities.hpp"
#include "planet-motion/schema/MotionContact.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
using ContactConstraint = std::array<CornerVectors, 2>;

// Generalized load per unit compressive impulse. First the centroid, then the extreme points of the patch.
[[nodiscard]] std::expected<std::vector<ContactConstraint>, MotionError> contactConstraints(
    const world::MatterView& atContact, const MotionContact& contact,
    std::span<const world::MaterialVolume> trajectoryEnd, bool sameComponent);
} // namespace derivean::simulation::motion
