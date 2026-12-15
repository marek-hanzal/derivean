#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::world::sphereBvh {

struct ColumnRayHit {
    std::uint32_t columnIndex = 0U;
    std::uint32_t surfaceCellIndex = 0U;
    double rayDistanceMeters = 0.0;
    core::Vector3Double hitPositionMeters{};
    core::Vector3Double surfaceNormalUnit{};
    double surfaceRadiusMeters = 0.0;
};

} // namespace derivean::world::sphereBvh
