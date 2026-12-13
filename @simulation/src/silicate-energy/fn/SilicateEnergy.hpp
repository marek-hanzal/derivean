#pragma once

#include "silicate-energy/schema/SilicateState.hpp"
#include <limits>
#include <optional>

namespace derivean::simulation::magma {

// Relative convergence threshold for volume and scaled specific energy.
inline constexpr double silicateInversionTolerance = 128. * std::numeric_limits<double>::epsilon();

// Both directions use zero internal energy at the dry solidus at zero pressure.
[[nodiscard]] std::optional<SilicateState> silicateAtPressure(double pressurePascals,
                                                              double temperatureKelvin) noexcept;

// Estimates only initialize iteration. In particular a transported portion
// need not have the same pressure as its new surroundings.
[[nodiscard]] std::optional<SilicateState> silicateAtEnergy(double densityKilogramsPerCubicMeter,
                                                            double internalEnergyJoulesPerKilogram,
                                                            double pressureEstimatePascals,
                                                            double temperatureEstimateKelvin) noexcept;

} // namespace derivean::simulation::magma
