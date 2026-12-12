#pragma once

#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::world {

struct CutMoments {
    double volumeCubicMeters{};
    Vector3Double centerMeters;
    std::array<Vector3Double, 3> inertiaPerKilogram{}; // About this centroid, in square metres.
};

} // namespace derivean::world
