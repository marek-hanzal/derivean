#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {
struct BoundaryPlane {
    std::array<Vector3Double, 3> cornersMeters;
    Vector3Double inward;
    Vector3Double absoluteProductSums;
};
} // namespace derivean::world
