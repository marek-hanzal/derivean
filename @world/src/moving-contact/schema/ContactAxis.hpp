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
};
} // namespace derivean::world::moving
