#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

// Reconstruction from the actual transfers, averaged over this interval.
// Reference surface for the top layer, radial midpoints for deeper layers.
struct PlateLayerMotion {
    double radiusMeters{};
    world::Vector3Double tangentVelocityMetersPerSecond;
    world::Vector3Double angularVelocityRadiansPerSecond;
    double outwardVelocityMetersPerSecond{};
    double strainRatePerSecond{}; // Second invariant with normal shortening from continuity.

    bool operator==(const PlateLayerMotion&) const = default;
};

} // namespace derivean::simulation::planet
