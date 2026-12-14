#pragma once
#include "hydrostatic-material/schema/MaterialRecoveryError.hpp"
#include "hydrostatic/schema/MaterialResponse.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

namespace derivean::simulation::hydrostatic {
[[nodiscard]] std::expected<MaterialResponse, thermodynamics::ThermodynamicError> evaluateMaterial(
    const MaterialRequest& request);

// One result per occupied point in S01 order. No radial profile or previous estimates enter recovery.
[[nodiscard]] std::expected<std::vector<thermodynamics::ThermodynamicState>, MaterialRecoveryError>
recoverMaterialStates(const world::MaterialFields& fields);
} // namespace derivean::simulation::hydrostatic
