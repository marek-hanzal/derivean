#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Affine coordinate of a point in one tangent patch. Evaluate as
// value + gradient . (point - patch centre) in planet axes.
struct TerrainCoordinate {
    double value;
    Vector3Double gradient;
};

} // namespace derivean::world
