#pragma once

#include "thermodynamics/schema/RadiogenicIsotope.hpp"

#include <cmath>
#include <numbers>
#include <span>

namespace derivean::simulation::columnThermal {

// Exact closed-form analytical radiogenic heat integral over [beginSeconds, beginSeconds + durationSeconds] [J/kg]
// using local duration directly so sub-32 s Day-Time intervals at 4.568 Gyr never lose precision in binary64.
[[nodiscard]] inline double integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(
    std::span<const thermodynamics::RadiogenicIsotope> isotopes, double referenceAgeSeconds, double beginSeconds,
    double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return 0.0;
    }
    double totalJoulesPerKilogram = 0.0;
    for (const auto& isotope : isotopes) {
        if (!(isotope.presentHeatProductionWattsPerKilogram > 0.0) || !(isotope.halfLifeSeconds > 0.0)) {
            continue;
        }
        const double decayConstantPerSecond = std::numbers::ln2 / isotope.halfLifeSeconds;
        const double startRate = isotope.presentHeatProductionWattsPerKilogram *
                                 std::exp(-decayConstantPerSecond * (beginSeconds - referenceAgeSeconds));
        const double exponent = decayConstantPerSecond * durationSeconds;
        // Exact integral startRate * (1 - exp(-lambda * dt)) / lambda using -expm1 for small dt accuracy.
        const double integral = exponent > 1.0e-12 ? (startRate * (-std::expm1(-exponent)) / decayConstantPerSecond)
                                                   : (startRate * durationSeconds);
        totalJoulesPerKilogram += integral;
    }
    return totalJoulesPerKilogram;
}

// Exact closed-form analytical radiogenic heat integral over [beginSeconds, endSeconds] [J/kg]
// for an arbitrary isotope array (Turcotte & Schubert 2014 Table 4.2, docs/credits.md).
[[nodiscard]] inline double integrateRadiogenicSpecificEnergyJoulesPerKilogram(
    std::span<const thermodynamics::RadiogenicIsotope> isotopes, double referenceAgeSeconds, double beginSeconds,
    double endSeconds) noexcept {
    if (!(endSeconds > beginSeconds)) {
        return 0.0;
    }
    return integrateRadiogenicSpecificEnergyOverDurationJoulesPerKilogram(isotopes, referenceAgeSeconds, beginSeconds,
                                                                          endSeconds - beginSeconds);
}

} // namespace derivean::simulation::columnThermal
