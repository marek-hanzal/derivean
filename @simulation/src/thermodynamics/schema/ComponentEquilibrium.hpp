#pragma once
#include "thermodynamics/schema/PhaseProperties.hpp"
#include <optional>

namespace derivean::simulation::thermodynamics {
// The two limits on heating can have the same liquid fraction, even zero.
struct ComponentEquilibrium {
    PhaseProperties lower;
    std::optional<PhaseProperties> upper{};
    // Only at a solid transition on the solidus. Both solids have zero liquid mass.
    std::optional<PhaseProperties> intermediateSolid{};
};
} // namespace derivean::simulation::thermodynamics
