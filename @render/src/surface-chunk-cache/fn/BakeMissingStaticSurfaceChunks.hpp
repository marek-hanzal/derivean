#pragma once

#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

void collectMissingAndStaleStaticSurfaceChunks(
    std::span<const glm::vec4> staticChunks,
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    const ChunkMagmaCrustContext& magmaCrustContext, std::vector<glm::vec4>& missingChunksOut,
    std::vector<SurfaceChunkCacheKey>& missingKeysOut,
    std::vector<CachedSurfaceChunkGeometry*>* resolvedEntriesOut = nullptr, bool highSpeedFlight = false);

void bakeMissingStaticSurfaceChunks(std::span<const glm::vec4> missingChunks,
                                    std::span<const SurfaceChunkCacheKey> missingKeys,
                                    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                    const engine::surfaceExplorer::SurfaceRelief* relief,
                                    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                    bool uniformPlanet, bool hasLiveBolideCraters, bool hasLiveSeismicEdits,
                                    core::WorkQueue* workQueue,
                                    std::vector<CachedSurfaceChunkGeometry>& builtChunksOut);

} // namespace derivean::render::world
