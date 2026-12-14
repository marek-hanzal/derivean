#pragma once
#include "planet-motion-force/schema/MotionForces.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/schema/MotionGravity.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionForces, MotionError> motionForces(const MotionMesh& mesh,
                                                                    const MotionMaterial& material,
                                                                    const MotionGravity& gravity);
} // namespace derivean::simulation::motion
