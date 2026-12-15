#pragma once
#include "terrain-detail/schema/Triangle.hpp"
#include "voxel-material/schema/VoxelMaterialTexture.hpp"

namespace derivean::render {
// An exposed S01 triangle can illuminate or shade a receiver outside its own draw, even off camera.
struct LightSurface {
    engine::terrainDetail::Triangle triangle;
    VoxelMaterialTexture material;

    bool operator==(const LightSurface&) const = default;
};
} // namespace derivean::render
