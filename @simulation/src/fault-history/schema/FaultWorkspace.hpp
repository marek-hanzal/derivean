#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "silicate-strength/schema/SilicateStrength.hpp"
#include "surface-strain/schema/SurfaceStrain.hpp"

namespace derivean::simulation::planet {

struct FaultWorkspace {
    FaultState state;
    std::vector<double> openingHeightsMeters;
    std::vector<double> openingSpecificEnergy;
    std::vector<SurfaceStrain> motion;
    std::vector<double> temperatureKelvin;
    std::vector<double> temperatureChangeKelvin;
    std::vector<SilicateStrength> strength;
};

} // namespace derivean::simulation::planet
