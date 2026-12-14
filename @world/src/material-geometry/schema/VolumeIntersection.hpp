#pragma once
#include "material-geometry/schema/IntersectionVertex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <vector>

namespace derivean::world {
struct VolumeIntersection {
    double volumeCubicMeters{};
    Vector3Double firstMomentMetersToFourth{};
    // Integral of the outer product of position relative to the supplied origin, in X, Y, Z row order.
    std::array<Vector3Double, 3> secondMomentMetersToFifth{};
    std::vector<IntersectionVertex> vertices;
};
} // namespace derivean::world
