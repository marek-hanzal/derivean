#pragma once
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/schema/VoxelMaterial.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "voxel-render/schema/VoxelTextureSlots.hpp"

namespace derivean::render {

[[nodiscard]] bool boxesOverlap(engine::voxelGrid::VoxelBox first, engine::voxelGrid::VoxelBox second);
[[nodiscard]] bool validTexture(const VoxelMaterialTexture& texture);
[[nodiscard]] std::optional<std::uint32_t> assignTexture(
    VoxelTerrain& terrain, VoxelTextureSlots& slots, const VoxelMaterial& material,
    std::span<const engine::voxelGrid::ExposedContribution> owners = {});
void addExposedFaces(VoxelTerrain& terrain, const engine::voxelGrid::Voxel& voxel, std::uint32_t textureSlot);
void finishAtlas(VoxelTerrain& terrain, const VoxelTextureSlots& slots);
} // namespace derivean::render
