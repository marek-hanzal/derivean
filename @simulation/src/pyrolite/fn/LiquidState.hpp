#pragma once

#include <optional>

namespace derivean::simulation::pyrolite {

inline constexpr double minimumLiquidTemperatureKelvin = 2000.;
inline constexpr double maximumLiquidTemperatureKelvin = 5500.;

[[nodiscard]] bool extrapolatedThermalPressure(double temperatureKelvin) noexcept;

// Volume for the liquid part of a dry mixture. A previous root is just a Newton starting point.
[[nodiscard]] std::optional<double> meltDensityKilogramsPerCubicMeter(double pressurePascals, double temperatureKelvin,
                                                                      double previousDensity = 0.) noexcept;

} // namespace derivean::simulation::pyrolite
