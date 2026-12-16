#pragma once

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

namespace derivean::simulation::crustalSurface {

// Applies data-driven EOS Clapeyron metamorphism (e.g. basalt <-> eclogite), lower-crustal anatexis
// (parent partial melt -> buoyant Upper Crust), and Houseman & Molnar (1997) Rayleigh-Taylor delamination
// of negatively buoyant dense metamorphic lower-crustal roots.
void applyStratigraphicMetamorphismAndAnatexis(const SpeciesPropertyLookup& lookup,
                                               const StratigraphyEvolutionInputs& inputs, double durationSeconds,
                                               CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr);

// Conservatively distributes newly differentiated 3D petrologic crustal increments produced in the current step
// onto each mantle column's L_surface children (never double-counting volcanic lava or refilling rifted basins).
void depositNewlyDifferentiatedColumnCrust(const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                           const StratigraphyEvolutionInputs& inputs,
                                           CrustalSurfaceState& stateInOut) noexcept;

} // namespace derivean::simulation::crustalSurface
