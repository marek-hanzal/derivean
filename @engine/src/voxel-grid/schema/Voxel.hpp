#pragma once
#include "voxel-grid/schema/VoxelIndex.hpp"
#include <cstddef>
#include <cstdint>

namespace derivean::engine::voxelGrid {
struct Voxel {
    VoxelIndex index;
    std::uint8_t exposedFaces = 0;
    std::size_t volumeContributionOffset = 0;
    std::size_t volumeContributionCount = 0;
    std::size_t exposedContributionOffset = 0;
    std::size_t exposedContributionCount = 0;
};
} // namespace derivean::engine::voxelGrid
