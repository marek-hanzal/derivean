#pragma once

#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::planet {

// Increments over one accepted interval. All vectors use planetary axes.
// The symmetric tensor includes radial dilation. Its off-diagonal entry
// is half the engineering shear. The height gradient is in metres per metre.
struct SurfaceStrain {
    world::Vector3Double up;
    world::Vector3Double east;
    world::Vector3Double north;
    world::Vector3Double tangentDisplacementMeters;
    double heightChangeMeters{};
    // Transport (up cross tangent displacement / reference radius) plus
    // spin around up. Differential uplift stays a separate vertical slip.
    world::Vector3Double rotationRadians;
    double radialRotationRadians{};
    double eastStrain{};
    double northStrain{};
    double eastNorthStrain{};
    world::Vector3Double heightChangeGradient;
};

} // namespace derivean::simulation::planet
