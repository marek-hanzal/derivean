#pragma once
#include <compare>
#include <cstdint>

namespace derivean::engine::voxelStream {
struct RegionCoordinate {
    std::int64_t column = 0;
    std::int64_t row = 0;
    std::int64_t layer = 0;

    auto operator<=>(const RegionCoordinate&) const = default;
};
} // namespace derivean::engine::voxelStream
