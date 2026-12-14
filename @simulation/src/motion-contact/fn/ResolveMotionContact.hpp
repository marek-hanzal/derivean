#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/schema/MotionContact.hpp"
#include "planet-motion/schema/MotionWork.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::motion {
// Call at the validated impact geometry with pre-impact corner velocities. A separating contact has no impulse.
[[nodiscard]] std::expected<void, MotionError> resolveMotionContact(const world::MatterView& atContact,
                                                                    const MotionContact& contact,
                                                                    const MotionMesh& mesh,
                                                                    std::span<const double> massesKilograms,
                                                                    std::span<CornerVectors> velocitiesMetersPerSecond,
                                                                    std::span<MotionWork> work);
} // namespace derivean::simulation::motion
