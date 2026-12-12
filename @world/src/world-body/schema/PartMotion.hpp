#pragma once
#include "world-frame/schema/MaterialFrame.hpp"

#include <vector>

namespace derivean::world {

// Derived from a single snapshot, in planet axes. Inertia columns are about centerOfMassMeters.
struct PartMotion {
    double massKilograms{};
    Vector3Double centerOfMassMeters;
    std::array<Vector3Double, 3> inertiaKilogramSquareMeters;
    Vector3Double momentumKilogramMetersPerSecond;
    Vector3Double angularVelocityRadiansPerSecond;
    // Integrated point velocities, indexed by portion ordinal. Includes rotation.
    std::vector<Vector3Double> portionMomentaKilogramMetersPerSecond{};
};

} // namespace derivean::world
