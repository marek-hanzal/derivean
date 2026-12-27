#pragma once

#include "seismic-mechanics/schema/LiveSeismicLedger.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"
#include "surface-clipmap/schema/SurfaceClipmapGridRegionTask.hpp"
#include "surface-clipmap/schema/SurfaceClipmapRingState.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <array>
#include <span>

namespace derivean::render::world {

// Subdivides queued clipmap grid regions into heaviest-ring-first tiles, bakes texels in parallel across workQueue,
// and refreshes each updated ring's thermal emission activity flag.
void bakeSurfaceClipmapGridRegions(std::span<const SurfaceClipmapGridRegionTask> tasks,
                                   std::array<SurfaceClipmapRingState, surfaceClipmapRingCount>& rings,
                                   const engine::surfaceExplorer::SurfaceRelief* relief,
                                   const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                   const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeFlow,
                                   const engine::surfaceBolides::LiveBolideCraterLedger* activeLiveBolides,
                                   const engine::seismicMechanics::LiveSeismicLedger* activeLiveSeismicEdits,
                                   const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                   core::WorkQueue* workQueue);

} // namespace derivean::render::world
