#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"

namespace derivean::simulation::motion {
// Componentwise uncertainty in m/s after reconstruction from stored momentum.
[[nodiscard]] world::Vector3Double velocityResolution(const world::MaterialVolume& volume,
                                                      const CornerVectors& velocities);
[[nodiscard]] std::expected<MotionMesh, MotionError> connectMotion(const world::MaterialFields& fields);
} // namespace derivean::simulation::motion
