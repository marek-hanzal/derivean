#pragma once

namespace derivean::simulation::planeCouetteFlow {

struct PlaneCouetteResponse {
    double velocityGradientPerSecond;
    double shearStressPascals;
    double forceOnStationaryWallNewtons;
    double drivingWallPowerWatts;
    double viscousHeatingWatts;
};

} // namespace derivean::simulation::planeCouetteFlow
