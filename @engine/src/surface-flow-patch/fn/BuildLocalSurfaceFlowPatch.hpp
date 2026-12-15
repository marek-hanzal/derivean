#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "time/schema/SimulationClock.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Initializes (or re-anchors) the local active 3D surface-flow patch from the authoritative Voronoi
// planet snapshot and relief. Produces zero active flow on frozen solid surfaces (zero fake waves).
void initializeLocalSurfaceFlowPatch(LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
                                     const surfaceExplorer::SurfaceRelief& baseRelief, glm::dvec3 centerDirectionUnit,
                                     const simulation::time::SimulationClock& initialClock);

} // namespace derivean::engine::surfaceFlowPatch
