#pragma once

namespace derivean::simulation::granularSlope {

struct GranularSlopeState {
    double leftMassKilograms;
    double rightMassKilograms;
    double dissipatedEnergyJoules = 0.0;
};

} // namespace derivean::simulation::granularSlope
