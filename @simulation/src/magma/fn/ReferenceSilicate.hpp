#pragma once

#include "magma/constant/InitialSilicate.hpp"
#include "magma/schema/MagmaOceanCell.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

// Reference enthalpy vanishes at the solidus. Invert h = c (T - Ts) + L f,
// using the linear equilibrium melt fraction of Nikolaou et al. (2019),
// equation 1. This is a material law at the reference pressure only.
[[nodiscard]] inline std::optional<MagmaOceanCell> evaluateReferenceSilicate(double silicateMassKilograms,
                                                                             double enthalpyJoules) noexcept {
    if (!std::isfinite(silicateMassKilograms) || silicateMassKilograms <= 0.0 || !std::isfinite(enthalpyJoules)) {
        return std::nullopt;
    }
    constexpr double liquidusEnthalpyJoulesPerKilogram =
        specificHeatJoulesPerKilogramKelvin * (referenceLiquidusKelvin - referenceSolidusKelvin) +
        latentHeatJoulesPerKilogram;
    const double specificEnthalpy = enthalpyJoules / silicateMassKilograms;
    const double meltFraction = std::clamp(specificEnthalpy / liquidusEnthalpyJoulesPerKilogram, 0.0, 1.0);
    const double temperatureKelvin =
        referenceSolidusKelvin +
        (specificEnthalpy - latentHeatJoulesPerKilogram * meltFraction) / specificHeatJoulesPerKilogramKelvin;
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= 0.0) {
        return std::nullopt;
    }
    return MagmaOceanCell{silicateMassKilograms, enthalpyJoules, temperatureKelvin, meltFraction};
}

} // namespace derivean::simulation::magma
