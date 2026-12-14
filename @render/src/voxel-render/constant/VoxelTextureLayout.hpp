#pragma once
#include <cstddef>
#include <cstdint>

namespace derivean::render {
inline constexpr std::uint32_t VoxelTextureWidth = 512;
inline constexpr std::uint32_t VoxelTextureMaximumHeight = 2048;
inline constexpr std::uint32_t TexelsPerVoxelMaterial = 2;
inline constexpr std::uint32_t ChannelsPerVoxelTexel = 4;
inline constexpr std::size_t MaximumVoxelMaterials =
    VoxelTextureWidth * VoxelTextureMaximumHeight / TexelsPerVoxelMaterial;
inline constexpr std::uint32_t VoxelFaceBits = 3;
} // namespace derivean::render
