#pragma once

namespace derivean::simulation::planePoiseuilleFlow {

struct PlanePoiseuilleResponse {
    double centerlineSpeedMetersPerSecond;
    double volumeFlowCubicMetersPerSecond;
    double wallShearStressPascals;
    double forceOnEachWallNewtons;
    double pressureForceOnFluidNewtons;
    double pressurePowerWatts;
    double viscousHeatingWatts;
};

} // namespace derivean::simulation::planePoiseuilleFlow
