#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <vector>

namespace derivean::simulation::thermodynamics {

struct MaterialRecoveryError {
    std::optional<std::size_t> cellIndex{};
    ThermodynamicError materialError;
};

// Recovers pressure, temperature, density, entropy, and phase fractions for every cell in fields
// using the supplied table-driven component laws.
[[nodiscard]] std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields, std::span<const ComponentLaw> laws);

// Recovers thermodynamic states using the default planetary material table.
[[nodiscard]] std::expected<std::vector<ThermodynamicState>, MaterialRecoveryError> recoverMaterialStates(
    const world::MaterialFields& fields);

} // namespace derivean::simulation::thermodynamics
