#pragma once

#include "crustal-surface/schema/ColumnCrustDifferentiationIncrement.hpp"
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
    // Per-column, per-layer, per-product-species differentiated volumes [m^3] at product reference density,
    // canonically sorted by (mantleColumnIndex, targetLayerIndex, productSpeciesKey) for conservative L_surface remap.
    std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> columnDifferentiatedCrustIncrements;
};

// Applies 100% data-driven igneous partial-melt differentiation (parent partial melt -> partialMeltProductComponent)
// and solid-state high-pressure / retrograde metamorphism (parent <-> metamorphicProductComponent) strictly from
// MaterialEquationOfState fields with zero component-name branching. Conserves total mass per conserved chemical
// family and cell internal energy identically.
[[nodiscard]] std::expected<PetrologicReactionSummary, std::string> applyPetrologicReactions(
    world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, double durationSeconds, core::WorkQueue* workQueue = nullptr,
    bool enableSurfaceShellIntracrustalAnatexis = true,
    std::span<const double> authoritativeColumnCrustThicknessMeters = {},
    std::span<const double> authoritativeColumnLithosphereThicknessMeters = {});

} // namespace derivean::simulation::crustalTectonics
