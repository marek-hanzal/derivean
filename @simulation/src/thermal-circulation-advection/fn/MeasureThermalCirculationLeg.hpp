#pragma once

#include "thermal-circulation-advection/schema/ThermalCirculationLegReadings.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::thermalCirculation {

// Two portions of the same single-phase material with common specific heat capacity.
[[nodiscard]] inline std::optional<ThermalCirculationLegReadings> measureThermalCirculationLeg(
    double originalTemperatureKelvin, double incomingTemperatureKelvin,
    double originalDensityKilogramsPerCubicMeter, double incomingDensityKilogramsPerCubicMeter,
    double incomingVolumeFraction
) noexcept {
    if (!std::isfinite(originalTemperatureKelvin) || originalTemperatureKelvin < 0.0 ||
        !std::isfinite(incomingTemperatureKelvin) || incomingTemperatureKelvin < 0.0 ||
        !std::isfinite(originalDensityKilogramsPerCubicMeter) || originalDensityKilogramsPerCubicMeter <= 0.0 ||
        !std::isfinite(incomingDensityKilogramsPerCubicMeter) || incomingDensityKilogramsPerCubicMeter <= 0.0 ||
        !(incomingVolumeFraction >= 0.0 && incomingVolumeFraction <= 1.0)) {
        return std::nullopt;
    }
    const double meanDensity = std::lerp(originalDensityKilogramsPerCubicMeter, incomingDensityKilogramsPerCubicMeter,
        incomingVolumeFraction);
    const double incomingMassFraction = (incomingVolumeFraction * incomingDensityKilogramsPerCubicMeter) / meanDensity;
    return ThermalCirculationLegReadings{std::lerp(originalTemperatureKelvin, incomingTemperatureKelvin, incomingMassFraction), meanDensity};
}

} // namespace derivean::simulation::thermalCirculation
