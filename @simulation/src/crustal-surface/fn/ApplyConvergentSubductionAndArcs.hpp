#pragma once

#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct ConvergentSubductionSummary {
    double subductedCrustVolumeCubicMeters = 0.0;
    double subductedCrustMassKilograms = 0.0;
    double mantleRecycledVolumeCubicMeters = 0.0;
    double mantleRecycledMassKilograms = 0.0;
    double arcEmplacedVolumeCubicMeters = 0.0;
    double arcEmplacedMassKilograms = 0.0;
    std::uint32_t activeTrenchCellCount = 0U;
    std::uint32_t activeArcCellCount = 0U;
};

// Evaluates continuous EOS slab-depth buoyancy (Cloos 1993; Stern 2002) along every converging Voronoi edge
// (v_close > 0) with zero discrete boundary-type switch statements or species-name checks:
// - Negatively buoyant mafic/eclogitic lithosphere subducts asymmetrically beneath the more buoyant overriding plate,
//   conservatively partitioning subducted mass between deep-mantle recycling and smooth barycentric offset arc
//   magmatism ~180 km inland behind the trench (generating ocean-ocean island arcs and one-sided Andean cordilleras).
// - Positively buoyant felsic continental crust resists subduction smoothly, producing double-vergent collisions.
// - Emits zero-mean flexural slab-pull trench deflection [m] when trenchFlexuralDrawdownMetersOut != nullptr.
[[nodiscard]] ConvergentSubductionSummary applyConvergentSubductionAndArcMagmatism(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>* trenchFlexuralDrawdownMetersOut = nullptr, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
