#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

void advanceStaticChunkTransitionAndAccounting(
    const SurfaceChunkCacheKey& key, CachedSurfaceChunkGeometry& entry, bool displayTimeEnabled,
    double currentDisplayTimeSeconds, std::size_t& totalStaticEstimatedBytes,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& lastFrameTransitionUpdatedCount);

void commitRebuiltStaticChunksWithMorphTransitions(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& totalStaticEstimatedBytes, std::size_t& lastFrameTransitionUpdatedCount, std::uint64_t frameCounter,
    bool displayTimeEnabled, double currentDisplayTimeSeconds, std::span<const glm::vec4> missingChunks,
    std::span<const SurfaceChunkCacheKey> missingKeys, std::vector<CachedSurfaceChunkGeometry>& builtChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters);

} // namespace derivean::render::world
