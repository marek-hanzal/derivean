#pragma once
#include "world-frame/schema/MaterialFrame.hpp"

namespace derivean::world {

// Derived from a single snapshot, in planet axes. Inertia columns are about centerOfMassMeters.
struct PartMotion {
    double massKilograms{};
    Vector3Double centerOfMassMeters;
    std::array<Vector3Double, 3> inertiaKilogramSquareMeters;
    Vector3Double momentumKilogramMetersPerSecond;
    Vector3Double angularVelocityRadiansPerSecond;
};

} // namespace derivean::world
