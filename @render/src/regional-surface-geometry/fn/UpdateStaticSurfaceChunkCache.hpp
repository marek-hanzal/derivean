#pragma once

#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/StaticSurfaceChunkCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>
#include <vector>

namespace derivean::render::world {

void clearStaticSurfaceChunkCache(StaticSurfaceChunkCache& cache) noexcept;

// Populates destination with static geometry for requestedChunks, meshing only uncached chunks via workQueue.
void assembleCachedStaticSurfaceChunks(StaticSurfaceChunkCache& cache, RegionalSurfaceGeometry& destination,
                                       RegionalSurfaceGeometry& missingBatchScratch,
                                       std::span<const glm::vec4> requestedChunks,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                       const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
                                       std::vector<RegionalSurfaceGeometry>& scratchBatches);

} // namespace derivean::render::world
