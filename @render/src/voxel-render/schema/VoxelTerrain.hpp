#pragma once
#include "voxel-grid/schema/VoxelIndex.hpp"
#include "voxel-render/schema/VoxelFaceInstance.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render {
struct VoxelTerrain {
    engine::voxelGrid::VoxelIndex origin;
    std::vector<VoxelFaceInstance> faces;
    std::uint32_t materialTextureHeight = 0;
    std::vector<float> materialTexels;

    bool operator==(const VoxelTerrain&) const = default;
};
} // namespace derivean::render
