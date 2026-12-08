#pragma once

#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/CoupledSettlingState.hpp"

#include <optional>

namespace derivean::simulation::settlingEnthalpy {

// The outermost two shells of the reference grid exchange volume at their shared face.
// The two closed shells start fully liquid and dissipate the mechanical work of settling.
[[nodiscard]] std::optional<CoupledSettlingState> evaluateCoupledSettling(
    const CoupledSettlingConfiguration& configuration, double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::settlingEnthalpy
