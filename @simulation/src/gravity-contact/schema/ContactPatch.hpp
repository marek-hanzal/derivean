#pragma once
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::simulation::gravity {
// Vertices are barycentric coordinates on the projection of the two ends of the
// depth segment (one projected point) and the two ends of the opposite rim.
struct ContactPatch {
    std::array<world::Vector3Double, 3> vertices;
    std::array<world::Vector3Double, 2> depth;
    std::array<world::Vector3Double, 2> rim;
    double fraction;
};
} // namespace derivean::simulation::gravity
