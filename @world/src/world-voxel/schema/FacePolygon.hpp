#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace derivean::world::intersection {

// A convex square gains at most one vertex per half-space. Coordinates are offsets from the cube centre.
struct FacePolygon {
    // Keep ordinary root queries inline. Independent orientations can add more planes.
    std::array<Vector3Double, 44> vertices{};
    std::size_t count{};
    std::vector<Vector3Double> overflow{};
};

} // namespace derivean::world::intersection
