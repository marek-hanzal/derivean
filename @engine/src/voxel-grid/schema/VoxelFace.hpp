#pragma once
#include <cstdint>

namespace derivean::engine::voxelGrid {
enum class VoxelFace : std::uint8_t {
    negativeX = 1,
    positiveX = 2,
    negativeY = 4,
    positiveY = 8,
    negativeZ = 16,
    positiveZ = 32,
};
} // namespace derivean::engine::voxelGrid
