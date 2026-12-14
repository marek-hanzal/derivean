#pragma once
#include "planet-motion-force/schema/MotionForces.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <stop_token>

namespace derivean::simulation::motion {
// Add the unilateral reaction to the corner acceleration and the owner's mean pressure acceleration.
[[nodiscard]] std::expected<void, MotionError> constrainMotionAcceleration(const world::MatterView& atContact,
                                                                           const MotionMesh& mesh,
                                                                           std::span<const double> massesKilograms,
                                                                           MotionForces& forces,
                                                                           std::stop_token cancellation = {});
} // namespace derivean::simulation::motion
