#pragma once

#include "phase-change/schema/PhaseChangeProperties.hpp"

namespace derivean::simulation::coolingChannel {

struct CoolingChannelMaterial {
    phaseChange::PhaseChangeProperties phase;
    double specificHeatCapacityJoulesPerKilogramKelvin = 0.0;
    double emissivity = 0.0;
};

} // namespace derivean::simulation::coolingChannel
