#pragma once
#include "chemistry/constant/StandardState.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::atmosphere {

// Effective molar mass of the dry vapor, Canup et al. (2015), equation 1.
inline constexpr double vaporKilogramsPerMole = .030;
inline constexpr double maximumFittedVaporTemperatureKelvin = 4000.;

// Visscher & Fegley (2013), equation 6, dry bulk silicate Earth, 2000–4000 K.
// Continue ln(P) along its tangent in 1/T beyond the fit. Use the same
// Clausius–Clapeyron slope for the specific heat of vaporization.
[[nodiscard]] inline double vaporSlopeKelvin(double temperatureKelvin) noexcept {
    return 1048.8 * std::numbers::ln10 + 14.60 * std::min(maximumFittedVaporTemperatureKelvin, temperatureKelvin);
}

[[nodiscard]] inline double saturationBars(double temperatureKelvin) noexcept {
    const double fitted = std::min(temperatureKelvin, maximumFittedVaporTemperatureKelvin);
    return std::exp((-51.17 - 1048.8 / fitted) * std::numbers::ln10 + 14.60 * std::log(fitted) +
                    vaporSlopeKelvin(fitted) * (1. / fitted - 1. / temperatureKelvin));
}

[[nodiscard]] inline double vaporizationJoulesPerKilogram(double temperatureKelvin) noexcept {
    return chemistry::gasConstantJoulesPerMoleKelvin * vaporSlopeKelvin(temperatureKelvin) / vaporKilogramsPerMole;
}
} // namespace derivean::simulation::atmosphere
