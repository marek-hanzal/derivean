#pragma once
#include "thermodynamics/schema/PhaseProperties.hpp"
#include <optional>

namespace derivean::simulation::thermodynamics {
// The two limits on heating can have the same liquid fraction, even zero.
struct ComponentEquilibrium {
    PhaseProperties lower;
    std::optional<PhaseProperties> upper{};
};
} // namespace derivean::simulation::thermodynamics
