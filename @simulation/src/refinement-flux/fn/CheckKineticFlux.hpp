#pragma once
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "refinement-flux/schema/FluxEnclosure.hpp"
#include "refinement-flux/schema/FluxKineticState.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] FluxEnclosure encloseKineticFlux(const FluxKineticState& state,
                                               const world::ExactMaterialFieldNumber& volume);
[[nodiscard]] std::expected<void, std::string> checkKineticFlux(
    const FluxEnclosure& before, const FluxEnclosure& after, const world::ExactMaterialFieldNumber& expectedChange,
    const world::ExactMaterialFieldNumber& absoluteContributions);
} // namespace derivean::simulation::transfer::detail
