#pragma once

namespace derivean::simulation::planet {

// Analytic conservative dry adiabatic neutral equilibrium target between lower and upper
// hydrostatic layers (Pierrehumbert 2010 Ch. 2 & 4; Vallis 2017 Ch. 3).
struct DryConvectiveNeutralState {
    bool isConvectivelyUnstable = false;
    double exnerPressureRatio = 1.0;
    double neutralLowerLayerTemperatureKelvin = 0.0;
    double neutralUpperLayerTemperatureKelvin = 0.0;
    double equilibriumEnergyTransferLowerToUpperJoulesPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::planet
