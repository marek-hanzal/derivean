#pragma once
#include <compare>
#include <cstdint>

namespace derivean::engine::voxelStream {
struct RegionCoordinate {
    std::int64_t coordinateX = 0;
    std::int64_t coordinateY = 0;
    std::int64_t coordinateZ = 0;

    auto operator<=>(const RegionCoordinate&) const = default;
};
} // namespace derivean::engine::voxelStream
