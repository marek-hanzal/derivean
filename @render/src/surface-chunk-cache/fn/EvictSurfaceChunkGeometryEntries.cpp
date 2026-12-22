#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"

#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"

#include <algorithm>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumStaticCacheEntries = 12'288U;
constexpr std::size_t maximumStaticCacheBytes = 192ULL * 1024ULL * 1024ULL;
constexpr std::size_t maximumDynamicBaseCacheEntries = 4'096U;

} // namespace

void evictStaticSurfaceChunkEntriesIfNeeded(
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash>& staticEntries,
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash>& activeTransitionKeys,
    std::size_t& totalStaticEstimatedBytes, std::uint64_t frameCounter) {
    if (staticEntries.size() <= maximumStaticCacheEntries && totalStaticEstimatedBytes <= maximumStaticCacheBytes) {
        return;
    }
    evictLeastRecentlyUsedEntries(
        staticEntries, frameCounter,
        [&]() noexcept {
            return staticEntries.size() <= (maximumStaticCacheEntries * 3U) / 4U &&
                   totalStaticEstimatedBytes <= (maximumStaticCacheBytes * 3U) / 4U;
        },
        [&](const CachedSurfaceChunkGeometry& entry) noexcept {
            totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, entry.estimatedBytes);
        });
    if (!activeTransitionKeys.empty()) {
        std::erase_if(activeTransitionKeys, [&](const SurfaceChunkCacheKey& key) noexcept {
            const auto iterator = staticEntries.find(key);
            return iterator == staticEntries.end() || !iterator->second.transitionActive;
        });
    }
}

void evictDynamicSurfaceChunkBasesIfNeeded(
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash>& dynamicBases,
    std::uint64_t frameCounter) {
    if (dynamicBases.size() <= maximumDynamicBaseCacheEntries) {
        return;
    }
    evictLeastRecentlyUsedEntries(
        dynamicBases, frameCounter,
        [&]() noexcept {
            return dynamicBases.size() <= (maximumDynamicBaseCacheEntries * 3U) / 4U;
        },
        [](const CachedDynamicChunkBase&) noexcept {
        });
}

} // namespace derivean::render::world
