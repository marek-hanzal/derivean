#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"
#include "chemistry/schema/OxideAmounts.hpp"
#include "chemistry/schema/OxygenBudget.hpp"

namespace derivean::simulation::planet {

// Derived from a single snapshot. Both precursor amounts are historical.
struct ChemicalBalance {
    using AtomMoles = std::array<double, chemistry::elementCount>;
    AtomMoles target{};
    AtomMoles impactor{};
    AtomMoles metal{};
    AtomMoles silicate{};
    AtomMoles gas{};
    std::array<double, atmosphere::gasCount> gasMoles{};
    double standardGasFormationEnthalpyJoules{};
    chemistry::OxideAmounts equivalents{};
    chemistry::OxygenBudget oxygen{};
};

} // namespace derivean::simulation::planet
