#pragma once
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/schema/VoxelLighting.hpp"
#include "voxel-render/schema/VoxelPassLighting.hpp"
#include <cstdint>
#include <optional>

namespace derivean::render {
// A single S01 receiver can only describe the local group for which it was sampled.
enum class LightReceiver { local, exterior };

[[nodiscard]] std::array<float, 4> passComponents(world::Vector3Double vector, double scalar);
[[nodiscard]] bool finiteComponents(std::array<float, 4> vector);
[[nodiscard]] std::optional<VoxelPassLighting> makeVoxelLighting(const VoxelLighting& light,
                                                                 world::Vector3Double towardCamera,
                                                                 std::uint32_t textureHeight, LightReceiver receiver,
                                                                 std::uint32_t textureWidth = VoxelTextureWidth);
} // namespace derivean::render
