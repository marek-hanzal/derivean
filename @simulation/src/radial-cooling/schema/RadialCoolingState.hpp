#pragma once

#include "radial-cooling/schema/InteriorTemperatureReadings.hpp"
#include "radiative-cooling/schema/RadiativeCoolingState.hpp"

namespace derivean::simulation::radialCooling {

struct RadialCoolingState {
    radiativeCooling::RadiativeCoolingState surface;
    InteriorTemperatureReadings interior;
    double interiorEnergyLossJoulesPerSquareMeter;
};

} // namespace derivean::simulation::radialCooling
