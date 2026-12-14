#pragma once
#include "planet-motion-mesh/schema/MotionMesh.hpp"

namespace derivean::simulation::motion {
[[nodiscard]] std::expected<std::vector<CornerVectors>, MotionError> solveInertia(
    const MotionMesh& mesh, std::span<const double> massesKilograms, std::span<const CornerVectors> forcesNewtons);
} // namespace derivean::simulation::motion
