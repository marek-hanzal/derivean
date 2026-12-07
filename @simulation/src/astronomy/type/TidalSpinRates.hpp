#pragma once

#include "astronomy/type/DoubleDoubleValue.hpp"

namespace derivean::simulation::astronomy {

struct TidalSpinRates {
    DoubleDoubleValue presentSiderealRadiansPerSecond;
    DoubleDoubleValue orbitalAngularMomentumScaleRadiansPerSecond;
    DoubleDoubleValue presentLunarRadiansPerSecond;
};

} // namespace derivean::simulation::astronomy
