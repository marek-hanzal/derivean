#pragma once
#include "matter-query/schema/VolumeContribution.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "voxel-grid/schema/ExposedContribution.hpp"
#include "voxel-grid/schema/Voxel.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include <vector>

namespace derivean::engine::voxelGrid {
struct Geometry {
    world::MatterView matter;
    VoxelBox box;
    // X varies fastest, then Y, then Z. Zero is empty. Other entries are one-based indices into voxels.
    std::vector<std::uint32_t> voxelIndices;
    std::vector<Voxel> voxels;
    std::vector<world::VolumeContribution> volumeContributions;
    std::vector<ExposedContribution> exposedContributions;
};
} // namespace derivean::engine::voxelGrid
