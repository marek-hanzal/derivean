#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::world {

// In probe-centred coordinates, inside means dot(normal, offset) <= distanceMeters.
struct CutPlane {
    Vector3Double normal;
    double distanceMeters{};
};

} // namespace derivean::world
