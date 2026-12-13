#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Displacement jump at the same contact point in common axes. Positive normal motion separates the sides.
struct ContactMotion {
    Vector3Double normal;
    double normalDisplacementMeters{};
    Vector3Double tangentialDisplacementMeters;
};

} // namespace derivean::world
