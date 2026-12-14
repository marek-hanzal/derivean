#pragma once
#include "isentropic/schema/IsentropicVolume.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/ThermodynamicError.hpp"
#include <expected>
#include <span>

namespace derivean::simulation::thermodynamics {
// Trial pressure is a search hint. The modulus estimates the local slope for the next S07 iteration.
[[nodiscard]] std::expected<IsentropicVolume, ThermodynamicError> recoverIsentrope(
    std::span<const world::ComponentMass> components, double volumeCubicMeters,
    double specificEntropyJoulesPerKilogramKelvin, double trialPressurePascals);
} // namespace derivean::simulation::thermodynamics
