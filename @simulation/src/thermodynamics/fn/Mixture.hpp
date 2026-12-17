#pragma once
#include "matter/schema/ComponentMass.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/PhaseConstraints.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include "thermodynamics/schema/ValidatedLawTable.hpp"
#include <expected>
#include <span>

namespace derivean::simulation::thermodynamics {
[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> evaluateAtPressureAndTemperature(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double pressurePascals,
    double temperatureKelvin, PhaseConstraints constraints = {},
    EvaluationPurpose purpose = EvaluationPurpose::occupiedVolume);

[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> recoverFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules, double warmStartPressurePascals = -1.0);

[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> recoverFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double volumeCubicMeters,
    double internalEnergyJoules);

// Recovers equilibrium pressure only without allocating ComponentPhases or computing entropy.
[[nodiscard]] std::expected<double, ThermodynamicError> recoverPressureFromVolumeAndEnergy(
    std::span<const world::ComponentMass> components, const ValidatedLawTable& validatedLaws, double volumeCubicMeters,
    double internalEnergyJoules);

[[nodiscard]] std::expected<ThermodynamicState, ThermodynamicError> evaluateAtPressureAndEntropy(
    std::span<const world::ComponentMass> components, std::span<const ComponentLaw> laws, double pressurePascals,
    double specificEntropyJoulesPerKilogramKelvin);
} // namespace derivean::simulation::thermodynamics
