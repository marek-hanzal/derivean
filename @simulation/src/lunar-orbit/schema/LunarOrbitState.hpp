#pragma once

#include "math/type/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

struct LunarOrbitState {
    math::Vector3Double earthCenteredPositionMeters;
    math::Vector3Double northDirectionUnit;
    math::Vector3Double primeMeridianDirectionUnit;
    double eclipticLongitudeRadians;
    double siderealPeriodSeconds;
};

} // namespace derivean::simulation::astronomy
