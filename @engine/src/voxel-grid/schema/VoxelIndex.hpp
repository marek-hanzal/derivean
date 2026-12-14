#pragma once
#include <compare>
#include <cstdint>

namespace derivean::engine::voxelGrid {
struct VoxelIndex {
    std::int64_t coordinateX = 0;
    std::int64_t coordinateY = 0;
    std::int64_t coordinateZ = 0;

    auto operator<=>(const VoxelIndex&) const = default;
};
} // namespace derivean::engine::voxelGrid
