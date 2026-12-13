#pragma once

namespace derivean::simulation::magma {

// Partial derivatives of specific volume (m³/kg) and internal energy (J/kg)
// with respect to the independent pressure (Pa) and temperature (K).
struct SilicateResponse {
    double volume;
    double energy;
    double volumePressure;
    double volumeTemperature;
    double energyPressure;
    double energyTemperature;
};

} // namespace derivean::simulation::magma
