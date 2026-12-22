#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

void tagBakedIncandescentLiveOverlays(bool& bakedWithIncandescentLiveBolideOut,
                                      bool& bakedWithIncandescentLiveSeismicOut, const SurfaceChunkCacheKey& key,
                                      const engine::surfaceExplorer::SurfaceRelief& relief,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      bool hasLiveBolideCraters, bool hasLiveSeismicEdits) noexcept;

void synchronizeLiveBolideOverlayCache(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>& dynamicBases,
    std::vector<SurfaceChunkCacheKey>& lastDynamicKeys, std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
    std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision, std::uint64_t& lastThermalRevision,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

void synchronizeLiveSeismicOverlayCache(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>& dynamicBases,
    std::vector<SurfaceChunkCacheKey>& lastDynamicKeys, std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
    std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision, std::uint64_t& lastThermalRevision,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

} // namespace derivean::render::world
