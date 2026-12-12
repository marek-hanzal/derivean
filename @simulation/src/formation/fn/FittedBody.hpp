#pragma once

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <cmath>

namespace derivean::simulation::formation {

// Nakajima et al. (2021), supplement S.1 and table S.4. Use this same
// reference for both sides of equation 3, independent of the live radius.
[[nodiscard]] inline double fittedRadiusMeters(double massKilograms) noexcept {
    const double logarithm = std::log(massKilograms / 6.39e22);
    const double exponent = 0.3412 + logarithm * (-8.90e-3 + logarithm * (9.1442e-4 - 7.4332e-5 * logarithm));
    return 1.5717e6 * std::exp(exponent * logarithm);
}

[[nodiscard]] inline double bindingEnergyJoules(double massKilograms, double radiusMeters) noexcept {
    return -(3.0 / 5.0) * gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * massKilograms *
           massKilograms / radiusMeters;
}

} // namespace derivean::simulation::formation
