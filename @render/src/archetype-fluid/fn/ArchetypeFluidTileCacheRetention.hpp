#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/ResolveArchetypeFluidTileCoverage.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

inline void synchronizeFluidFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                          const engine::surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
                                          std::uint64_t landingGeneration,
                                          ArchetypeFluidFrameIdentity& activeFrameIdentityInOut,
                                          ArchetypeFluidTileCacheMap& tileCache, TileFluidGpuArenaState& opaqueArena,
                                          TileFluidGpuArenaState& translucentArena, bool& initialWarmupCompletedInOut) {
    const ArchetypeFluidFrameIdentity nextIdentity =
        makeArchetypeFluidFrameIdentity(explorer, relief, radiusMeters, landingGeneration);
    if (activeFrameIdentityInOut.initialized && nextIdentity == activeFrameIdentityInOut) {
        return;
    }
    const bool chartBasisChanged = !activeFrameIdentityInOut.initialized ||
                                   activeFrameIdentityInOut.eastAxis != nextIdentity.eastAxis ||
                                   activeFrameIdentityInOut.upAxis != nextIdentity.upAxis ||
                                   activeFrameIdentityInOut.southAxis != nextIdentity.southAxis ||
                                   activeFrameIdentityInOut.planetRadiusMeters != nextIdentity.planetRadiusMeters ||
                                   activeFrameIdentityInOut.landingGeneration != nextIdentity.landingGeneration ||
                                   activeFrameIdentityInOut.sourceRunIdentity != nextIdentity.sourceRunIdentity;
    if (chartBasisChanged) {
        tileCache.clear();
        invalidateTileFluidGpuArena(opaqueArena);
        invalidateTileFluidGpuArena(translucentArena);
        initialWarmupCompletedInOut = false;
    }
    activeFrameIdentityInOut = nextIdentity;
}

inline void evictStaleFluidTileCacheEntries(ArchetypeFluidTileCacheMap& tileCache) {
    if (tileCache.size() <= archetypeFluidMaximumCachedTiles) {
        return;
    }
    std::vector<std::pair<std::uint64_t, ArchetypeFluidBoundsKey>> agedKeys;
    agedKeys.reserve(tileCache.size());
    for (const auto& [boundsKey, entry] : tileCache) {
        agedKeys.emplace_back(entry.lastUsedFrame, boundsKey);
    }
    const std::size_t removeCount = tileCache.size() - archetypeFluidMaximumCachedTiles;
    std::nth_element(agedKeys.begin(), agedKeys.begin() + static_cast<std::ptrdiff_t>(removeCount), agedKeys.end(),
                     [](const auto& left, const auto& right) noexcept {
                         return left.first < right.first;
                     });
    for (std::size_t index = 0U; index < removeCount; ++index) {
        tileCache.erase(agedKeys[index].second);
    }
}

[[nodiscard]] inline double computeFluidTileHorizontalDistanceMeters(glm::dvec2 observerChartMeters,
                                                                     const ArchetypeFluidBoundsKey& key) noexcept {
    const double minimumEast = static_cast<double>(key.westMeters);
    const double maximumEast = minimumEast + static_cast<double>(key.edgeMeters);
    const double minimumSouth = static_cast<double>(key.northMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(key.edgeMeters);
    const double deltaEast = std::max({minimumEast - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEast});
    const double deltaSouth =
        std::max({minimumSouth - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouth});
    return std::hypot(deltaEast, deltaSouth);
}

inline void retainCachedFallbackTileForUpload(
    const ArchetypeFluidBoundsKey& missingBounds, ArchetypeFluidTileCacheMap& tileCache, std::uint64_t frameCounter,
    std::unordered_set<ArchetypeFluidBoundsKey, ArchetypeFluidBoundsKeyHash>& seenUploadBounds,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeOpaqueTilesOut,
    std::vector<std::shared_ptr<const CompiledArchetypeFluidTile>>& activeTranslucentTilesOut) {
    const auto pushTileIfNew = [&](const ArchetypeFluidBoundsKey& candidateBounds, CachedFluidTileEntry& entry) {
        entry.lastUsedFrame = frameCounter;
        if (!entry.tile || !entry.tile->hasFluid || !seenUploadBounds.insert(candidateBounds).second) {
            return;
        }
        if (entry.tile->passKind == ArchetypeFluidPassKind::Opaque) {
            activeOpaqueTilesOut.push_back(entry.tile);
        } else if (entry.tile->passKind == ArchetypeFluidPassKind::Translucent) {
            activeTranslucentTilesOut.push_back(entry.tile);
        }
    };

    if (missingBounds.edgeMeters >= 2 * engine::surfaceExplorer::smallestSurfaceChunkMeters) {
        const std::int32_t childEdge = missingBounds.edgeMeters / 2;
        bool allChildrenCached = true;
        for (int southQuadrant = 0; southQuadrant < 2; ++southQuadrant) {
            for (int eastQuadrant = 0; eastQuadrant < 2; ++eastQuadrant) {
                const ArchetypeFluidBoundsKey childBounds{
                    .westMeters = missingBounds.westMeters + eastQuadrant * childEdge,
                    .northMeters = missingBounds.northMeters + southQuadrant * childEdge,
                    .edgeMeters = childEdge,
                };
                if (const auto childIterator = tileCache.find(childBounds); childIterator != tileCache.end()) {
                    pushTileIfNew(childBounds, childIterator->second);
                } else {
                    allChildrenCached = false;
                }
            }
        }
        if (allChildrenCached) {
            return;
        }
    }

    std::int32_t ancestorEdge = missingBounds.edgeMeters;
    for (int level = 0; level < 4; ++level) {
        if (ancestorEdge >= engine::surfaceExplorer::maximumSurfaceChunkEdgeMeters) {
            break;
        }
        ancestorEdge *= 2;
        const ArchetypeFluidBoundsKey ancestorBounds{
            .westMeters = snapFluidCoordinateDown(missingBounds.westMeters, ancestorEdge),
            .northMeters = snapFluidCoordinateDown(missingBounds.northMeters, ancestorEdge),
            .edgeMeters = ancestorEdge,
        };
        if (const auto ancestorIterator = tileCache.find(ancestorBounds); ancestorIterator != tileCache.end()) {
            pushTileIfNew(ancestorBounds, ancestorIterator->second);
            return;
        }
    }
}

} // namespace derivean::render::archetypeFluid::detail
