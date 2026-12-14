#pragma once
#include "voxel-render/schema/VoxelLighting.hpp"
#include "voxel-render/schema/VoxelPassLighting.hpp"
#include <cstdint>
#include <optional>

namespace derivean::render {
[[nodiscard]] std::array<float, 4> passComponents(world::Vector3Double vector, double scalar);
[[nodiscard]] bool finiteComponents(std::array<float, 4> vector);
[[nodiscard]] std::optional<VoxelPassLighting> makeVoxelLighting(const VoxelLighting& light,
                                                                 world::Vector3Double towardCamera,
                                                                 std::uint32_t textureHeight);
} // namespace derivean::render
