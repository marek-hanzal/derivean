#pragma once
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/schema/VoxelMaterial.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include <unordered_map>

namespace derivean::render {
using VoxelTextureSlots = std::unordered_multimap<std::uint64_t, std::uint32_t>;

[[nodiscard]] bool boxesOverlap(engine::voxelGrid::VoxelBox first, engine::voxelGrid::VoxelBox second);
[[nodiscard]] bool validTexture(const VoxelMaterialTexture& texture);
[[nodiscard]] std::optional<std::uint32_t> assignTexture(VoxelTerrain& terrain, VoxelTextureSlots& slots,
                                                         const VoxelMaterial& material);
void addExposedFaces(VoxelTerrain& terrain, const engine::voxelGrid::Voxel& voxel, std::uint32_t textureSlot);
void finishAtlas(VoxelTerrain& terrain);
} // namespace derivean::render
