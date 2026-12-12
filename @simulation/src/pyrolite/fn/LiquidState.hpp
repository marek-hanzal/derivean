#pragma once

#include "pyrolite/schema/LiquidState.hpp"

#include <optional>

namespace derivean::simulation::pyrolite {

inline constexpr double minimumLiquidTemperatureKelvin = 2000.;
inline constexpr double maximumLiquidTemperatureKelvin = 5500.;

[[nodiscard]] bool extrapolatedThermalPressure(double temperatureKelvin) noexcept;

// Volume for the liquid part of a dry mixture. A previous root is just a Newton starting point.
[[nodiscard]] std::optional<double> meltDensityKilogramsPerCubicMeter(double pressurePascals, double temperatureKelvin,
                                                                      double previousDensity = 0.) noexcept;

// Homogeneous liquid only. These functions do not determine phase stability.
[[nodiscard]] std::optional<LiquidState> liquidAtPressureTemperature(double pressurePascals,
                                                                     double temperatureKelvin) noexcept;

[[nodiscard]] std::optional<LiquidState> liquidAtVolumeEnergy(double massKilograms, double volumeCubicMeters,
                                                              double relativeInternalEnergyJoules) noexcept;

} // namespace derivean::simulation::pyrolite
