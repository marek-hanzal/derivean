#pragma once
#include "forsterite/constant/Reference.hpp"

namespace derivean::simulation::forsterite {
// Tsuchiya et al. (2004), extrapolated as described in docs/forsterite.md.
inline constexpr double transitionSlopePascalsPerKelvin = 7.5e6;
inline constexpr double transitionReferencePascals =
    125.e9 + transitionSlopePascalsPerKelvin * (referenceTemperatureKelvin - 2750.);
inline constexpr double transitionMaximumPascals =
    transitionReferencePascals +
    transitionSlopePascalsPerKelvin * (maximumTemperatureKelvin - referenceTemperatureKelvin);

[[nodiscard]] inline double transitionKelvin(double pressurePascals) {
    return referenceTemperatureKelvin +
           (pressurePascals - transitionReferencePascals) / transitionSlopePascalsPerKelvin;
}
} // namespace derivean::simulation::forsterite
