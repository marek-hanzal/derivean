#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

// Both velocities refer to the same point. Resolve second minus first
// along the normal (positive opening) and the strike (positive slip).
struct PlateContactMotion {
    world::Vector3Double firstVelocityMetersPerSecond;
    world::Vector3Double secondVelocityMetersPerSecond;
    double separationMetersPerSecond{};
    double slidingMetersPerSecond{};

    bool operator==(const PlateContactMotion&) const = default;
};

} // namespace derivean::simulation::planet
