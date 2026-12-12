#pragma once

#include "world-voxel/schema/VoxelPart.hpp"

#include <vector>

namespace derivean::world {

struct VoxelIntersection {
    std::vector<VoxelPart> parts;
    double outsideCubicMeters{};
    double closureErrorCubicMeters{};
};

} // namespace derivean::world
