#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

struct PetrologicReactionSummary {
    double differentiatedMassKilograms = 0.0;
    double metamorphosedMassKilograms = 0.0;
    bool compositionChanged = false;
    std::vector<double> columnNewLowerCrustThicknessMeters;
    std::vector<std::uint8_t> columnNewLowerCrustSpeciesKeys;
    std::vector<double> columnNewUpperCrustThicknessMeters;
    std::vector<std::uint8_t> columnNewUpperCrustSpeciesKeys;
};

// Applies 100% data-driven igneous partial-melt differentiation (parent partial melt -> partialMeltProductComponent)
// and solid-state high-pressure / retrograde metamorphism (parent <-> metamorphicProductComponent) strictly from
// MaterialEquationOfState fields with zero component-name branching. Conserves total mass per conserved chemical
// family and cell internal energy identically.
[[nodiscard]] std::expected<PetrologicReactionSummary, std::string> applyPetrologicReactions(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, double durationSeconds, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
