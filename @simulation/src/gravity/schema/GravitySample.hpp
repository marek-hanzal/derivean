#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity {
// Value at one position in planet coordinates. The potential is zero at infinity.
struct GravitySample {
    double potentialJoulesPerKilogram;
    world::Vector3Double accelerationMetersPerSecondSquared;
};
} // namespace derivean::simulation::gravity
