#pragma once
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/schema/VoxelMaterial.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "voxel-render/schema/VoxelTextureSlots.hpp"
#include <span>
#include <unordered_map>

namespace derivean::render {

using SurfaceMaterials = std::unordered_map<std::uint32_t, VoxelMaterialTexture>;
[[nodiscard]] std::expected<VoxelMaterialTexture, std::string> surfaceMaterial(
    SurfaceMaterials& materials, std::uint32_t point,
    std::span<const simulation::thermodynamics::ThermodynamicState> states);
[[nodiscard]] bool boxesOverlap(engine::voxelGrid::VoxelBox first, engine::voxelGrid::VoxelBox second);
[[nodiscard]] bool validTexture(const VoxelMaterialTexture& texture);
[[nodiscard]] std::optional<std::uint32_t> assignTexture(VoxelTerrain& terrain, VoxelTextureSlots& slots,
                                                         const VoxelMaterial& material,
                                                         std::optional<std::uint32_t> volumePointPlusOne = std::nullopt,
                                                         std::span<const std::uint16_t> connected = {});
void addExposedFaces(VoxelTerrain& terrain, const engine::voxelGrid::Voxel& voxel, std::uint32_t textureSlot);
void finishAtlas(VoxelTerrain& terrain, const VoxelTextureSlots& slots);
} // namespace derivean::render
