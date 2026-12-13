#pragma once
#include "gas-thermodynamics/fn/GasProperties.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "surface-contact/fn/SilicateVapor.hpp"

#include <numeric>

namespace derivean::simulation::atmosphere {
[[nodiscard]] inline double totalKilograms(const chemistry::ElementMasses& elements) noexcept {
    return std::accumulate(elements.begin(), elements.end(), 0.);
}

[[nodiscard]] inline double molecularEnthalpy(const GasAmounts& moles, const GasProperties& properties) noexcept {
    return std::inner_product(moles.begin(), moles.end(), properties.enthalpyJoulesPerMole.begin(), 0.);
}

// Thin hydrostatic column: the integral of p dV equals gravitational energy
// above the base for uniform gravity. Do not separately charge lift or expansion.
[[nodiscard]] inline double columnEnthalpy(const GasAmounts& moles, double vaporKilograms, double temperature,
                                           const GasProperties& properties) noexcept {
    return molecularEnthalpy(moles, properties) +
           vaporKilograms *
               (magma::referenceEnthalpyJoulesPerKilogram(temperature) + vaporizationJoulesPerKilogram(temperature));
}
} // namespace derivean::simulation::atmosphere
