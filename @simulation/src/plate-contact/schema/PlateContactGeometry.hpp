#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

// Unit axes at the shared arc midpoint, expressed in planetary coordinates.
struct PlateContactGeometry {
    world::Vector3Double up;
    world::Vector3Double normal; // From the first column into the second.
    world::Vector3Double strike; // Up cross normal.
    double lengthMeters{};       // Arc length on the reference sphere.
    double separationMeters{};   // Centre chord projected onto the normal.

    bool operator==(const PlateContactGeometry&) const = default;
};

} // namespace derivean::simulation::planet
