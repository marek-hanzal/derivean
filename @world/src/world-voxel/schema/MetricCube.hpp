#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::world {

// The centre and three orthonormal directions are planet-fixed throughout an edit.
struct MetricCube {
    Vector3Double centerMeters;
    std::array<Vector3Double, 3> axes;
    double edgeMeters{};
};

} // namespace derivean::world
