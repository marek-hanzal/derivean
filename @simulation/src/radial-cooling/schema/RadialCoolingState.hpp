#pragma once

#include "radial-cooling/schema/ConvectiveHeatReadings.hpp"
#include "radial-cooling/schema/InteriorTemperatureReadings.hpp"
#include "radiative-cooling/schema/RadiativeCoolingState.hpp"

namespace derivean::simulation::radialCooling {

struct RadialCoolingState {
    radiativeCooling::RadiativeCoolingState surface;
    InteriorTemperatureReadings interior;
    double surfaceMeltFraction;
    double initialEnergyJoulesPerSquareMeter;
    double interiorEnergyLossJoulesPerSquareMeter;
    ConvectiveHeatReadings convection;
};

} // namespace derivean::simulation::radialCooling
