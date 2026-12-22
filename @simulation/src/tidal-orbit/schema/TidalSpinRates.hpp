#pragma once

#include "double-double/schema/DoubleDouble.hpp"

namespace derivean::simulation::astronomy {

struct TidalSpinRates {
    doubleDouble::DoubleDoubleValue presentSiderealRadiansPerSecond;
    doubleDouble::DoubleDoubleValue orbitalAngularMomentumScaleRadiansPerSecond;
    doubleDouble::DoubleDoubleValue presentLunarRadiansPerSecond;
};

} // namespace derivean::simulation::astronomy
