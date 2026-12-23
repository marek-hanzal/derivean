#include "surface-chunk-cache/fn/EvictSurfaceChunkGeometryEntries.hpp"

#include "surface-chunk-cache/fn/EvictLeastRecentlyUsed.hpp"

#include <algorithm>

namespace derivean::render::world {
namespace {

constexpr std::size_t maximumStaticCacheEntries = 12'288U;
constexpr std::size_t maximumStaticCacheBytes = 192ULL * 1024ULL * 1024ULL;
constexpr std::size_t maximumDynamicCacheEntries = 4'096U;

template <typename EntryType>
void evictDynamicMapIfNeeded(std::unordered_map<SurfaceChunkCacheKey, EntryType, SurfaceChunkCacheKeyHash>& entries,
                             std::uint64_t frameCounter) {
    if (entries.size() <= maximumDynamicCacheEntries) {
        return;
    }
    evictLeastRecentlyUsedEntries(
        entries, frameCounter,
        [&]() noexcept {
            return entries.size() <= (maximumDynamicCacheEntries * 3U) / 4U;
        },
        [](const EntryType&) noexcept {
        });
}

} // namespace

void evictStaticSurfaceChunkEntriesIfNeeded(SurfaceChunkGeometryMap& staticEntries,
                                            SurfaceChunkKeySet& activeTransitionKeys,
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

void evictDynamicSurfaceChunkBasesIfNeeded(DynamicChunkBaseMap& dynamicBases,
                                           SurfaceChunkGeometryMap& dynamicBakedEntries, std::uint64_t frameCounter) {
    if (dynamicBases.size() <= maximumDynamicCacheEntries) {
        return;
    }
    evictDynamicMapIfNeeded(dynamicBases, frameCounter);
    if (!dynamicBakedEntries.empty()) {
        std::erase_if(dynamicBakedEntries, [&](const auto& entry) noexcept {
            return !dynamicBases.contains(entry.first);
        });
    }
}

void evictDynamicBakedSurfaceChunkEntriesIfNeeded(SurfaceChunkGeometryMap& dynamicBakedEntries,
                                                  std::uint64_t frameCounter) {
    evictDynamicMapIfNeeded(dynamicBakedEntries, frameCounter);
}

} // namespace derivean::render::world
