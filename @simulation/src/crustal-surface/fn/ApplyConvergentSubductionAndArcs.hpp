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
    double subductedBoundWaterMassKilograms = 0.0;
    double arcRetainedWaterMassKilograms = 0.0;
    double degassedWaterMassKilograms = 0.0;
    double mantleRecycledWaterMassKilograms = 0.0;
    std::uint32_t activeTrenchCellCount = 0U;
    std::uint32_t activeArcCellCount = 0U;
    double arcFluxFiftyPercentAreaFraction = 0.0;
    double arcFluxNinetyPercentAreaFraction = 0.0;
    std::vector<ColumnRecycledCrustMass> columnSubductionRecycledMasses;
};

// Evaluates pre-eclogite EOS column buoyancy (Cloos 1993) and frame-invariant symmetric tangent strain-rate obliquity
// along every converging Voronoi edge with zero discrete boundary-type switch statements or species-name checks:
// - Cold negatively buoyant oceanic lithosphere subducts asymmetrically at physical 1x convergent flux beneath the
//   more buoyant overriding plate, conservatively partitioning subducted mass between deep-mantle recycling (mapped to
//   3D mantle columns via Sinkhorn area-preserving weights when mapping is supplied) and grid-resolved coherence-gated
//   offset arc magmatism (Stern 2002; Clift & Vannucchi 2004; Tatsumi 2005), uniformly annealing plasticDamage and
//   accumulating persistent trench-localized slab pull (Forsyth & Uyeda 1975).
// - Positively buoyant hot basalt over plumes and felsic continental crust have strictly zero subductability.
// - Emits flux-tied zero-mean flexural slab-bending trench deflection [m] smoothed over physical L_flex ~ 100 km.
[[nodiscard]] ConvergentSubductionSummary applyConvergentSubductionAndArcMagmatism(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>* trenchFlexuralDrawdownMetersOut = nullptr, core::WorkQueue* workQueue = nullptr,
    std::vector<double>* cellRecycledSlabThermalDeficitJoulesOut = nullptr,
    const sphericalMultigrid::MantleToSurfaceGridMapping* mapping = nullptr,
    std::vector<float>* cellSubductedCrustFractionOut = nullptr);

} // namespace derivean::simulation::crustalSurface
