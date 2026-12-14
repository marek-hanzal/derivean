#pragma once
#include "material-geometry/fn/Orientation.hpp"
#include <array>
#include <cstddef>

namespace derivean::world::moving {
using CornerPaths = std::array<DirectedSegment, 8>;
using Edge = std::array<std::size_t, 2>;

// Indices 0..3 name the first volume and 4..7 the second. Cross the two directed edges.
struct ContactAxis {
    Edge first;
    Edge second;

    // Along this axis both ends of a generating edge have the same projection.
    [[nodiscard]] constexpr std::size_t representative(std::size_t corner) const {
        return corner == first[1] ? first[0] : (corner == second[1] ? second[0] : corner);
    }
};
} // namespace derivean::world::moving
