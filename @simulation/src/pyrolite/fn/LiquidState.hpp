#pragma once

#include "pyrolite/schema/LiquidState.hpp"

#include <optional>

namespace derivean::simulation::pyrolite {

// Homogeneous liquid only. These functions do not determine phase stability.
[[nodiscard]] std::optional<LiquidState> liquidAtPressureTemperature(double pressurePascals,
                                                                     double temperatureKelvin) noexcept;

[[nodiscard]] std::optional<LiquidState> liquidAtVolumeEnergy(double massKilograms, double volumeCubicMeters,
                                                              double relativeInternalEnergyJoules) noexcept;

} // namespace derivean::simulation::pyrolite
