#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::equilibrium {

using Amounts = std::array<double, chemistry::elementCount>;

// Each phase is an ideal solution of its listed species. Assign a unique
// phase to a pure substance or to a candidate at a fixed composition.
struct Species {
    Amounts atomsPerMolecule{};
    std::size_t phase{};
};

} // namespace derivean::simulation::equilibrium
