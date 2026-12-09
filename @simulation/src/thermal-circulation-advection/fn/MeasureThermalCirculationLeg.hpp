#pragma once

#include "thermal-circulation-advection/schema/ThermalCirculationLegReadings.hpp"

#include <cmath>

namespace derivean::simulation::thermalCirculation {

// Two portions of the same single-phase material with common specific heat capacity.
[[nodiscard]] inline ThermalCirculationLegReadings measureThermalCirculationLeg(
    double originalTemperatureKelvin, double incomingTemperatureKelvin,
    double originalDensityKilogramsPerCubicMeter, double incomingDensityKilogramsPerCubicMeter,
    double incomingVolumeFraction
) noexcept {
    const double meanDensity = std::lerp(originalDensityKilogramsPerCubicMeter, incomingDensityKilogramsPerCubicMeter,
        incomingVolumeFraction);
    const double incomingMassFraction = (incomingVolumeFraction * incomingDensityKilogramsPerCubicMeter) / meanDensity;
    return {std::lerp(originalTemperatureKelvin, incomingTemperatureKelvin, incomingMassFraction), meanDensity};
}

} // namespace derivean::simulation::thermalCirculation
