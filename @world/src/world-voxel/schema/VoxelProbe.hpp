#pragma once

#include "world-voxel/constant/VoxelSize.hpp"

namespace derivean::world {

struct VoxelProbe {
    double edgeMeters = voxelEdgeMeters;
    double yawDegrees{};
    double pitchDegrees{};
    double rollDegrees{};
};

} // namespace derivean::world
