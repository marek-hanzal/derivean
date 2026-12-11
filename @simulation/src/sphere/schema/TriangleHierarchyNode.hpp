#pragma once

#include "math/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::sphere {

struct TriangleHierarchyNode {
    math::Vector3Double centroidDirection;
    std::array<std::uint32_t, 4> childNodeIndices{0U, 0U, 0U, 0U};
    std::uint32_t leafTriangleIndex = 0U;
    bool isLeafNode = false;
};

} // namespace derivean::simulation::sphere
