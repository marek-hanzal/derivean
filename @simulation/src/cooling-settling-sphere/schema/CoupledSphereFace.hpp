#pragma once

#include "settling-enthalpy/schema/SettlingFaceTransfer.hpp"

namespace derivean::simulation::coolingSettlingSphere {

struct CoupledSphereFace {
    double radiusMeters = 0.0;
    double maximumRateCubicMetersPerSecond = 0.0;
    settlingEnthalpy::SettlingFaceTransfer transfer{};
};

} // namespace derivean::simulation::coolingSettlingSphere
