#pragma once

#include "equilibrium/schema/State.hpp"
#include "silicate-equilibrium/schema/ThermalProperties.hpp"

#include <optional>

namespace derivean::simulation::silicate {

// Returns no derivative if the stencil crosses a phase or model boundary.
[[nodiscard]] std::optional<ThermalProperties> thermalProperties(const equilibrium::State& state);

} // namespace derivean::simulation::silicate
