#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Authoritative instantaneous planet-fixed sky state of a single major Solar System planet.
struct SolarSystemPlanetState {
    math::Vector3Double geocentricDirectionUnit{1.0, 0.0, 0.0};
    double heliocentricDistanceAstronomicalUnits = 1.0;
    double geocentricDistanceAstronomicalUnits = 1.0;
    double apparentAngularRadiusRadians = 0.0;
    double phaseAngleRadians = 0.0;
    double illuminatedFraction = 1.0;
    double apparentVisualMagnitude = 0.0;
    double ringOpeningSine = 0.0;
    math::Vector3Double chromaticityLinearRgb{1.0, 1.0, 1.0};
    math::Vector3Double ringPlaneNorthDirectionUnit{0.0, 1.0, 0.0};
};

} // namespace derivean::simulation::astronomy
