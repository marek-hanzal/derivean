#pragma once

#include "double-double/schema/DoubleDouble.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory {
    doubleDouble::DoubleDoubleValue meanLongitudeAdvanceRadians;
    doubleDouble::DoubleDoubleValue equivalentPrecessionSeconds;
    double meanMotionRadiansPerSecond = 0.0;
};

} // namespace derivean::simulation::astronomy
