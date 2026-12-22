#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::world {

void evictStaticSurfaceChunkEntriesIfNeeded(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& totalStaticEstimatedBytes, std::uint64_t frameCounter);

void evictDynamicSurfaceChunkBasesIfNeeded(
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>& dynamicBases,
    std::uint64_t frameCounter);

} // namespace derivean::render::world
