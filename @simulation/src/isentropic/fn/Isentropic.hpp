#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <expected>
#include <span>

namespace derivean::simulation::thermodynamics {
[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> evaluateAtPressureAndEntropy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double pressurePascals,
    double specificEntropyJoulesPerKilogramKelvin);
} // namespace derivean::simulation::thermodynamics
