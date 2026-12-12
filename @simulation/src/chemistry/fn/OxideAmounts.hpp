#pragma once

#include "chemistry/constant/MolarMass.hpp"
#include "chemistry/schema/OxideAmounts.hpp"
#include "chemistry/schema/OxygenBudget.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::chemistry {

[[nodiscard]] inline std::optional<OxideAmounts> oxideAmounts(const ElementMasses& elements) noexcept {
    OxideAmounts amounts;
    for (std::size_t index = 0; index < elementCount; ++index) {
        const double moles = elements[index] / kilogramsPerMole[index];
        if (!std::isfinite(moles) || moles < 0.) {
            return {};
        }
        amounts.moles[index] = moles;
    }
    for (const auto& entry : oxideBasis) {
        amounts.moles[entry.element] /= entry.elementAtoms;
    }
    return amounts;
}

[[nodiscard]] inline std::optional<ElementMasses> elementMasses(const OxideAmounts& amounts) noexcept {
    auto atoms = amounts.moles;
    for (const auto& entry : oxideBasis) {
        atoms[entry.element] *= entry.elementAtoms;
    }
    ElementMasses elements{};
    for (std::size_t index = 0; index < elementCount; ++index) {
        elements[index] = atoms[index] * kilogramsPerMole[index];
        if (!std::isfinite(elements[index]) || atoms[index] < 0.) {
            return {};
        }
    }
    return elements;
}

[[nodiscard]] inline std::optional<OxygenBudget> oxygenBudget(const OxideAmounts& amounts) noexcept {
    const auto& moles = amounts.moles;
    for (const double quantity : moles) {
        if (!(quantity >= 0.) || !std::isfinite(quantity)) {
            return {};
        }
    }
    double dry = 0.;
    double dissolved = 0.;
    for (const auto& entry : oxideBasis) {
        const double demand = entry.oxygenAtoms * moles[entry.element];
        if (entry.element == hydrogen || entry.element == carbon) {
            dissolved += demand;
        } else if (entry.element != iron) {
            dry += demand;
        }
    }
    const double remaining = moles[oxygen] - (dry + dissolved);
    const double ferrous = remaining - moles[iron];
    const double ferric = ferrous - 0.5 * moles[iron];
    // Change only the formal sulfur valence. S²⁻ replaces one O²⁻, S⁶⁺ consumes three.
    // These are charge-budget endpoints (Thomas & Wood, 2026), not a speciation law.
    const double sulfide = ferrous + moles[sulfur];
    const double sulfate = ferrous - 3. * moles[sulfur];
    if (!std::isfinite(ferric) || !std::isfinite(sulfide) || !std::isfinite(sulfate)) {
        return {};
    }
    return OxygenBudget{moles[oxygen], dry, dissolved, moles[iron], ferrous, ferric, sulfide, sulfate};
}

} // namespace derivean::simulation::chemistry
