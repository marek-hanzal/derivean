#pragma once

#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::world {

void tagBakedIncandescentLiveOverlays(bool& bakedWithIncandescentLiveBolideOut,
                                      bool& bakedWithIncandescentLiveSeismicOut, const SurfaceChunkCacheKey& key,
                                      const engine::surfaceExplorer::SurfaceRelief& relief,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      bool hasLiveBolideCraters, bool hasLiveSeismicEdits) noexcept;

void synchronizeLiveBolideOverlayCache(SurfaceChunkGeometryMap& staticEntries, SurfaceChunkKeySet& activeTransitionKeys,
                                       DynamicChunkBaseMap& dynamicBases, SurfaceChunkGeometryMap& dynamicBakedEntries,
                                       std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
                                       std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
                                       std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision,
                                       std::uint64_t& lastThermalRevision,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                       const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

void synchronizeLiveSeismicOverlayCache(SurfaceChunkGeometryMap& staticEntries,
                                        SurfaceChunkKeySet& activeTransitionKeys, DynamicChunkBaseMap& dynamicBases,
                                        SurfaceChunkGeometryMap& dynamicBakedEntries,
                                        std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
                                        std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
                                        std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision,
                                        std::uint64_t& lastThermalRevision,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                        const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

} // namespace derivean::render::world
