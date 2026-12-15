#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::world::voronoiSphere {

struct TriangleHierarchyNode {
    Vector3Double centroidDirection;
    std::array<std::uint32_t, 4> childNodeIndices{0U, 0U, 0U, 0U};
    std::uint32_t leafTriangleIndex = 0U;
    bool isLeafNode = false;
};

} // namespace derivean::world::voronoiSphere
