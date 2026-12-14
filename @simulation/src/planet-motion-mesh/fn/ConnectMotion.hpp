#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<MotionMesh, MotionError> connectMotion(const world::MaterialFields& fields);
} // namespace derivean::simulation::motion
