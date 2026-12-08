#pragma once

namespace derivean::simulation::thermalColumnPair {

struct ThermalColumnReadings {
    double surfaceTemperatureKelvin;
    double upperTemperatureKelvin;
    double lowerTemperatureKelvin;
    double storedEnergyJoulesPerSquareMeter;
    double emittedEnergyJoulesPerSquareMeter;
};

} // namespace derivean::simulation::thermalColumnPair
