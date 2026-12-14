#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {
struct IntersectionVertex {
    // All coordinates are relative to the supplied origin. Bounds enclose the exact vertex componentwise.
    Vector3Double positionMeters;
    Vector3Double lowerMeters;
    Vector3Double upperMeters;
};
} // namespace derivean::world
