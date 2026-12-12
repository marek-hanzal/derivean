#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::world::intersection {

// A convex square gains at most one vertex per half-space. Coordinates are offsets from the cube centre.
struct FacePolygon {
    // At most 24 box/grid planes and eight topology cuts per incident piece.
    std::array<Vector3Double, 44> vertices{};
    std::size_t count{};
};

} // namespace derivean::world::intersection
