#pragma once

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

namespace derivean::simulation::crustalSurface {

// Applies data-driven EOS Clapeyron metamorphism (e.g. basalt <-> eclogite), lower-crustal anatexis
// (parent partial melt -> buoyant Upper Crust), and Houseman & Molnar (1997) Rayleigh-Taylor delamination
// of negatively buoyant dense metamorphic lower-crustal roots, explicitly accounting for all recycled volume/mass.
[[nodiscard]] StratigraphicPetrologySummary applyStratigraphicMetamorphismAndAnatexis(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    core::WorkQueue* workQueue = nullptr, const sphericalMultigrid::MantleToSurfaceGridMapping* mapping = nullptr);

// Conservatively distributes newly differentiated 3D petrologic crustal product volumes [m^3] produced in the
// current step onto each mantle column's L_surface children using normalized child-area weights (sum w_i == 1),
// supporting multiple distinct product species per column/layer without species overwrite.
[[nodiscard]] DifferentiatedCrustDepositSummary depositNewlyDifferentiatedColumnCrust(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const StratigraphyEvolutionInputs& inputs,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr,
    const SpeciesPropertyLookup* lookup = nullptr, bool enableDepletedMantleKeelGrowth = true);

} // namespace derivean::simulation::crustalSurface
