#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/schema/MotionContact.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
// A positive time can use the current position only after proving the collision and its spatial resolution.
[[nodiscard]] bool withinMotionContactResolution(const world::MatterView& start, const MotionContact& contact,
                                                 std::span<const world::MaterialVolume> trajectoryEnd);

// Supply the validated impact geometry, or the start and full predictor for an unresolved displacement.
[[nodiscard]] std::expected<void, MotionError> resolveMotionContact(
    const world::MatterView& atContact, const MotionContact& contact, const MotionMesh& mesh,
    std::span<const double> massesKilograms, std::span<CornerVectors> velocitiesMetersPerSecond,
    std::span<MotionWork> work, std::span<const world::MaterialVolume> trajectoryEnd = {});
} // namespace derivean::simulation::motion
