#pragma once

#include "chemistry/fn/OxideAmounts.hpp"
#include "magma/fn/SilicateInventory.hpp"

namespace derivean::simulation::planet {

// Evaluate one kilogram of the actual owner's recipe, independent of the volume of the probe.
[[nodiscard]] inline std::optional<chemistry::OxygenBudget> portionOxygenPerKilogram(
    const world::MaterialIdentity& identity, const world::MaterialComposition& composition) {
    if (identity != magma::retainedSilicateIdentity()) {
        return {};
    }
    const auto fractions = magma::silicateFractions(composition);
    const auto equivalents = fractions ? chemistry::oxideAmounts(*fractions) : std::nullopt;
    return equivalents ? chemistry::oxygenBudget(*equivalents) : std::nullopt;
}

inline constexpr double milligramsPerMoleOfOxygenAtoms = chemistry::kilogramsPerMole[chemistry::oxygen] * 1.e6;

} // namespace derivean::simulation::planet
