#pragma once

#include "astronomy/schema/DoubleDoubleValue.hpp"

namespace derivean::simulation::astronomy {

struct LunarTidalTrajectory {
    DoubleDoubleValue meanLongitudeAdvanceRadians;
    DoubleDoubleValue equivalentPrecessionSeconds;
    double meanMotionRadiansPerSecond = 0.0;
};

} // namespace derivean::simulation::astronomy
