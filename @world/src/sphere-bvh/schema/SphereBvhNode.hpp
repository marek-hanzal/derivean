#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::world::sphereBvh {

struct SphereBvhNode {
    core::Vector3Double centerMeters{};
    double radiusMeters = 0.0;
    std::array<std::uint32_t, 4> childOrColumnIndices{0U, 0U, 0U, 0U};
    std::uint32_t childCount = 0U;
    bool isLeaf = false;
};

} // namespace derivean::world::sphereBvh
