#pragma once

#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"

namespace derivean::simulation::postImpact {

namespace detail {

[[nodiscard]] consteval double computeCompileTimeSquareRoot(double value) noexcept {
    if (value <= 0.0) {
        return 0.0;
    }
    double estimate = value > 1.0 ? value : 1.0;
    for (int iteration = 0; iteration < 64; ++iteration) {
        const double nextEstimate = 0.5 * (estimate + value / estimate);
        if (nextEstimate == estimate) {
            break;
        }
        estimate = nextEstimate;
    }
    return estimate;
}

} // namespace detail

// Two compliant banks each use the silicate lateral diffusion length at the 1,000 Julian year checkpoint.
inline constexpr double lidDeformationBankWidthMeters = detail::computeCompileTimeSquareRoot(
    mantleConductivityWattsPerMeterKelvin * (1000.0 * 365.25 * 86400.0) /
    (mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin));

} // namespace derivean::simulation::postImpact
