#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Authoritative instantaneous planet-fixed sky state of the periodic Great Comet.
struct PeriodicCometState {
    math::Vector3Double geocentricDirectionUnit{1.0, 0.0, 0.0};
    math::Vector3Double antiSunwardTailAxisUnit{1.0, 0.0, 0.0};
    math::Vector3Double dustTailAxisUnit{0.0, 0.0, 1.0};
    double heliocentricDistanceAstronomicalUnits = 10.0;
    double geocentricDistanceAstronomicalUnits = 10.0;
    double activityIntensity = 0.0;
    double apparentTailLengthRadians = 0.0;
    double apparentComaRadiusRadians = 0.0;
};

} // namespace derivean::simulation::astronomy
