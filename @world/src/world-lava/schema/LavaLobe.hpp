#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Chord radii about the vent direction. A nonzero inner radius selects
// an annular sector with a unit bearing in the vent tangent plane.
struct LavaLobe {
    Vector3Double direction{};
    double radiusMeters{};
    double volumeCubicMeters{};
    double innerRadiusMeters{};
    Vector3Double axis{};
};

} // namespace derivean::world
