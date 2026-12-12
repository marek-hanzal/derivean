#pragma once
#include <optional>

namespace derivean::simulation::pyrolite {
inline constexpr double maximumSolidTableTemperatureKelvin = 4500.;
[[nodiscard]] std::optional<double> solidDensityKilogramsPerCubicMeter(double pressurePascals,
                                                                       double temperatureKelvin) noexcept;
} // namespace derivean::simulation::pyrolite
