#pragma once

#include <cmath>
#include <optional>

namespace derivean::simulation::thermalExpansion {

// First-order density change at fixed pressure and composition. Use for small relative changes.
[[nodiscard]] inline std::optional<double> computeThermalDensityChangeKilogramsPerCubicMeter(
    double referenceDensityKilogramsPerCubicMeter, double volumetricThermalExpansionPerKelvin,
    double referenceTemperatureKelvin, double temperatureKelvin
) noexcept {
    if (!std::isfinite(referenceDensityKilogramsPerCubicMeter) || referenceDensityKilogramsPerCubicMeter <= 0.0 ||
        !std::isfinite(volumetricThermalExpansionPerKelvin) ||
        !std::isfinite(referenceTemperatureKelvin) || referenceTemperatureKelvin < 0.0 ||
        !std::isfinite(temperatureKelvin) || temperatureKelvin < 0.0) {
        return std::nullopt;
    }
    const double relativeChange = -volumetricThermalExpansionPerKelvin * (temperatureKelvin - referenceTemperatureKelvin);
    const double densityChange = referenceDensityKilogramsPerCubicMeter * relativeChange;
    if (!std::isfinite(densityChange) || densityChange <= -referenceDensityKilogramsPerCubicMeter ||
        !std::isfinite(referenceDensityKilogramsPerCubicMeter + densityChange)) {
        return std::nullopt;
    }
    return densityChange;
}

} // namespace derivean::simulation::thermalExpansion
