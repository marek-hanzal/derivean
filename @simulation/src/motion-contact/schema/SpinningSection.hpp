#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::motion {
struct SpinningSection {
    using Coordinate = double world::Vector3Double::*;
    Coordinate longitudinal;
    Coordinate transverse;
    Coordinate vertical;
    double longitudinalSlope;
    double transverseSlope;
    double tiltPerSecond;
    double shearPerSecond;
    double spacingMeters;
};
} // namespace derivean::simulation::motion
