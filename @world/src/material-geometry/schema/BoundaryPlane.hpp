#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {
struct BoundaryPlane {
    Vector3Double origin;
    Vector3Double inward;
    Vector3Double absoluteProductSums;
};
} // namespace derivean::world
