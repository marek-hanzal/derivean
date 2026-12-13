#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::equilibrium {

using Amounts = std::array<double, chemistry::elementCount>;

// Phases default to ideal solutions. Assign a unique
// phase to a pure substance or to a candidate at a fixed composition.
struct Species {
    Amounts atomsPerMolecule{};
    std::size_t phase{};
};

} // namespace derivean::simulation::equilibrium
