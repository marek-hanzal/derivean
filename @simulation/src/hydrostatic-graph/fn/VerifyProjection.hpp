#pragma once
#include "hydrostatic/schema/RadialInput.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::simulation::hydrostatic::binding {
[[nodiscard]] std::string shellLocation(const RadialShell& shell);

// Recovery has already finished without access to the profile. Compare only after that independent solve.
[[nodiscard]] std::expected<void, std::string> verifyProjection(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> recovered,
    std::span<const std::size_t> layerByPoint, const RadialInput& input, const RadialSolution& solution);
} // namespace derivean::simulation::hydrostatic::binding
