#pragma once

#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

inline constexpr std::size_t maximumStaticCacheEntries = 12'288U;
inline constexpr std::size_t maximumStaticCacheBytes = 192ULL * 1024ULL * 1024ULL;

[[nodiscard]] inline bool needsStaticSurfaceChunkEviction(std::size_t entryCount, std::size_t estimatedBytes) noexcept {
    return entryCount > maximumStaticCacheEntries || estimatedBytes > maximumStaticCacheBytes;
}

void evictStaticSurfaceChunkEntriesIfNeeded(SurfaceChunkGeometryMap& staticEntries,
                                            SurfaceChunkKeySet& activeTransitionKeys,
                                            std::size_t& totalStaticEstimatedBytes, std::uint64_t frameCounter);

void evictDynamicSurfaceChunkBasesIfNeeded(DynamicChunkBaseMap& dynamicBases,
                                           SurfaceChunkGeometryMap& dynamicBakedEntries, std::uint64_t frameCounter);

void evictDynamicBakedSurfaceChunkEntriesIfNeeded(SurfaceChunkGeometryMap& dynamicBakedEntries,
                                                  std::uint64_t frameCounter);

} // namespace derivean::render::world
