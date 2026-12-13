#pragma once
#include "chemistry/constant/StandardState.hpp"
#include <cmath>

namespace derivean::simulation::atmosphere {
// Sossi et al. (2023), H2O equivalent mass fraction per sqrt(bar).
inline constexpr double waterFractionPerRootBar = 524.e-6;
// Libourel et al. (2003), molecular branch, mol per gram per atmosphere.
inline constexpr double nitrogenMolesPerKilogramBar = 2.21e-9 * 1000. / 1.01325;
inline constexpr double maximumCarbonDioxideBars = 815.;
inline constexpr double maximumWaterBars = 2000.;

// Bower et al. (2022), equations 2–3. Return mass fraction per bar.
// Dixon's 23 cm³/mol pressure correction in J/mol for pressures in bar.
inline double carbonatePressureWork(double pressureBars) noexcept {
    return 2.3 * (pressureBars - 1.);
}

inline double carbonateFractionPerBar(double pressureBars, double temperatureKelvin) noexcept {
    const double ratio = 3.8e-7 * std::exp(-carbonatePressureWork(pressureBars) /
                                           (chemistry::gasConstantJoulesPerMoleKelvin * temperatureKelvin));
    return 44. * ratio / (36.594 - 44. * pressureBars * ratio);
}
} // namespace derivean::simulation::atmosphere
