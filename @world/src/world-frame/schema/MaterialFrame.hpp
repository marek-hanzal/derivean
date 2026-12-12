#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {

struct MaterialFrame {
    Vector3Double originMeters;
    std::array<Vector3Double, 3> axes;
};

} // namespace derivean::world
