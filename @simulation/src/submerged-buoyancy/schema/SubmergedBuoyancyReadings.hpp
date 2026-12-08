#pragma once

namespace derivean::simulation::submergedBuoyancy {

struct SubmergedBuoyancyReadings {
    double pressureDifferencePascals;
    double upwardPressureForceNewtons;
    double downwardWeightNewtons;
    double netUpwardForceNewtons;
};

} // namespace derivean::simulation::submergedBuoyancy
