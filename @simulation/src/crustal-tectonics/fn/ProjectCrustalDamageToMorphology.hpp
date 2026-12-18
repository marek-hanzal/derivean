#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "matter/schema/MaterialFields.hpp"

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

} // namespace derivean::simulation::crustalTectonics
