#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Signed sphere at local point x in metres: x·x + 2 center·x + residual.
// Retain the compensated constant term across changes of orientation.
struct CarriedCut {
    Vector3Double center;
    double residual{};
    bool inside{};
};

} // namespace derivean::world
