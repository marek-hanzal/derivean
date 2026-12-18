#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MaterialFields.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalTectonics {

// One-way conservative Sinkhorn projection of authoritative L_surface plasticDamage onto L_mantle
// PlanetaryMorphologyMemory::columns[*].accumulatedPlasticStrain so 3D buoyant melt conduits see active L_surface
// rift/arc damage pathways while intact yield stresses passed to L_surface remain strictly unweakened (zero double
// weakening; Sinkhorn 1964; Bercovici & Ricard 2014).
void projectCrustalSurfaceDamageToMorphologyMemory(const world::MaterialFields& fields,
                                                   const crustalSurface::CrustalSurfaceState& crustalSurface,
                                                   PlanetaryMorphologyMemory& morphologyMemoryInOut,
                                                   core::WorkQueue* workQueue = nullptr);

// Projects authoritative 2D crustal column thickness breakdown (basal lower crust vs overlying upper + surface cap +
// pending mobile lava) onto coarse 3D mantle columns via Sinkhorn area-preserving support weights with exact 1T == NT
// bitwise parity, using the shared CrustalStratigraphyHelpers definition.
[[nodiscard]] std::vector<crustalSurface::CrustalColumnThicknessBreakdown>
projectAuthoritativeCrustThicknessBreakdownToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue = nullptr, const crustalSurface::SpeciesPropertyLookup* lookup = nullptr);

// Projects authoritative 2D crustal column total thickness (lower + upper + surface cap + pending mobile lava) onto
// coarse 3D mantle columns via Sinkhorn area-preserving support weights with exact 1T == NT bitwise parity.
[[nodiscard]] std::vector<double> projectAuthoritativeCrustThicknessToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue = nullptr);

// Projects authoritative 2D mechanical/thermal lithosphere thickness (thermal lithosphere + depleted cratonic keel,
// bounded below by total crustal thickness) onto coarse 3D mantle columns via Sinkhorn area-preserving support weights
// with exact 1T == NT bitwise parity, matching McKenzie & Bickle (1988) P_LAB overburden pressure.
[[nodiscard]] std::vector<double> projectAuthoritativeLithosphereThicknessToMantleColumns(
    const world::MaterialFields& fields, const crustalSurface::CrustalSurfaceState& crustalSurface,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalTectonics
