#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::world::voronoiSphere {

struct DelaunayTriangle {
    std::array<std::uint32_t, 3> vertexIndices{0U, 0U, 0U};
    // neighborTriangleIndices[edgeSlot] shares edge (vertexIndices[edgeSlot], vertexIndices[(edgeSlot + 1) % 3]).
    std::array<std::uint32_t, 3> neighborTriangleIndices{0U, 0U, 0U};
    core::Vector3Double circumcenterDirection;
    core::Vector3Double centroidDirection;
};

} // namespace derivean::world::voronoiSphere
