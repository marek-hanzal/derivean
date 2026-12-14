#pragma once
#include "planet-motion/fn/MotionVelocities.hpp"
#include <optional>

namespace derivean::simulation::motion {
using CornerIndices = std::array<std::size_t, 4>;

struct MotionMesh {
    std::vector<CornerIndices> nodes;
    std::vector<std::array<std::optional<std::size_t>, 4>> neighbors;
    std::vector<std::size_t> components;
    std::vector<CornerVectors> velocities;
    std::size_t nodeCount = 0;
};
} // namespace derivean::simulation::motion
