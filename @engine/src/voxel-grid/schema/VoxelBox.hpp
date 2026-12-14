#pragma once
#include "voxel-grid/schema/VoxelIndex.hpp"

namespace derivean::engine::voxelGrid {
struct VoxelBox {
    VoxelIndex lower;
    VoxelIndex upper;

    bool operator==(const VoxelBox&) const = default;
};
} // namespace derivean::engine::voxelGrid
