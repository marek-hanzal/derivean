#pragma once
#include "terrain-light/schema/LightSurface.hpp"
#include "voxel-grid/schema/VoxelBox.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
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
    // Exclusive with faces. Only an aligned flight page can use six-bit coordinates.
    std::vector<std::uint32_t> pageFaces;

    std::uint32_t materialTextureWidth = VoxelTextureWidth;

    engine::voxelGrid::VoxelBox receiverBounds;
    std::vector<LightSurface> lightSurfaces;

    bool operator==(const VoxelTerrain&) const = default;
};
} // namespace derivean::render
