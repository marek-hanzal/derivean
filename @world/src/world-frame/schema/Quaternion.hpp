#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

struct Quaternion {
    double scalar{1.};
    Vector3Double vector{};
};

} // namespace derivean::world
