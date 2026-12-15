#pragma once

#include "surface-flow/schema/SurfaceFlowMixtureProperties.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::surfaceFlow {

// Evaluates data-driven continuum mixture properties at the state's authoritative pressure directly from
// MaterialEquationOfState component laws with zero material-name branches or hardcoded threshold overrides.
[[nodiscard]] std::expected<SurfaceFlowMixtureProperties, std::string> evaluateSurfaceFlowMixture(
    const thermodynamics::ThermodynamicState& state, std::span<const thermodynamics::ComponentLaw> laws);

} // namespace derivean::simulation::surfaceFlow
