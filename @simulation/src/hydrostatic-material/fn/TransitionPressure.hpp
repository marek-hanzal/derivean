#pragma once
#include "hydrostatic/schema/MaterialRequest.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::simulation::hydrostatic {
// Verify uniqueness of constrained transitions, including a trial already at coexistence.
[[nodiscard]] std::expected<thermodynamics::ThermodynamicState, thermodynamics::ThermodynamicError> constrainTransition(
    const MaterialRequest& request, std::span<const thermodynamics::ComponentLaw> laws,
    std::expected<thermodynamics::ThermodynamicState, thermodynamics::ThermodynamicError> trial);
} // namespace derivean::simulation::hydrostatic
