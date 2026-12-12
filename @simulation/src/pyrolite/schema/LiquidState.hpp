#pragma once

#include "interior/schema/MeltProperties.hpp"

namespace derivean::simulation::pyrolite {

// Differences from liquid at the cooler zero-pressure isotherm. No chemical formation offsets.
struct LiquidState {
    double densityKilogramsPerCubicMeter;
    double temperatureKelvin;
    double relativeInternalEnergyJoulesPerKilogram;
    double relativeEntropyJoulesPerKilogramKelvin;
    double relativeEnthalpyJoulesPerKilogram;
    interior::MeltProperties properties;
    bool extrapolatedThermalPressure;
};

} // namespace derivean::simulation::pyrolite
