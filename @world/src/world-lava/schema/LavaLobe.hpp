#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// Compact reconstruction of one station. Radius is measured by chord on the reference sphere.
struct LavaLobe {
    Vector3Double direction{};
    double radiusMeters{};
    double volumeCubicMeters{};
};

} // namespace derivean::world
