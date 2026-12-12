#pragma once

#include "magma/constant/InitialSilicate.hpp"
#include "magma/schema/ReferenceSilicatePhase.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] inline double referenceEnthalpyJoulesPerKilogram(double temperatureKelvin) noexcept {
    if (temperatureKelvin > referenceLiquidusKelvin) {
        return liquidusEnthalpyJoulesPerKilogram +
               liquidHeatCapacityJoulesPerKilogramKelvin * (temperatureKelvin - referenceLiquidusKelvin);
    }
    const double fraction = std::max(0.0, (temperatureKelvin - referenceSolidusKelvin) /
                                              (referenceLiquidusKelvin - referenceSolidusKelvin));
    return specificHeatJoulesPerKilogramKelvin * (temperatureKelvin - referenceSolidusKelvin) +
           latentHeatJoulesPerKilogram * fraction;
}

// Reference enthalpy vanishes at the solidus. Below the liquidus invert
// h = c (T - Ts) + L f with Nikolaou et al. (2019), equation 1. The hot
// liquid branch uses its own heat capacity with a continuous join.
[[nodiscard]] inline std::optional<ReferenceSilicatePhase> evaluateReferenceSilicate(double silicateMassKilograms,
                                                                                     double enthalpyJoules) noexcept {
    if (!std::isfinite(silicateMassKilograms) || silicateMassKilograms <= 0.0 || !std::isfinite(enthalpyJoules)) {
        return std::nullopt;
    }
    const double specificEnthalpy = enthalpyJoules / silicateMassKilograms;
    const double meltFraction = std::clamp(specificEnthalpy / liquidusEnthalpyJoulesPerKilogram, 0.0, 1.0);
    const double temperatureKelvin =
        specificEnthalpy > liquidusEnthalpyJoulesPerKilogram
            ? referenceLiquidusKelvin +
                  (specificEnthalpy - liquidusEnthalpyJoulesPerKilogram) / liquidHeatCapacityJoulesPerKilogramKelvin
            : referenceSolidusKelvin +
                  (specificEnthalpy - latentHeatJoulesPerKilogram * meltFraction) / specificHeatJoulesPerKilogramKelvin;
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= 0.0) {
        return std::nullopt;
    }
    return ReferenceSilicatePhase{temperatureKelvin, meltFraction};
}

} // namespace derivean::simulation::magma
