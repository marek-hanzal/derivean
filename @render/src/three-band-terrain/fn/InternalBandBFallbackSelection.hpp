#pragma once

#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/ExcludedBandBoundsIndex.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

namespace derivean::render::world::detail {

struct CachedBandBMeshletEntry {
    std::shared_ptr<const CompiledBandBMeshletTile> tile;
    std::uint64_t lastUsedFrame = 0U;
    bool bakedWithIncandescentLiveBolide = false;
    bool bakedWithIncandescentLiveSeismic = false;
};

using BandBMeshletTileCacheMap =
    std::unordered_map<BandBMeshletTileKey, CachedBandBMeshletEntry, BandBMeshletTileKeyHash>;

struct ResolvedBandBTileReference {
    BandBMeshletTileKey key{};
    std::shared_ptr<const CompiledBandBMeshletTile> tile;
};

[[nodiscard]] inline bool findResidentBandBTileForBounds(BandBMeshletTileCacheMap& tileCache,
                                                         const SurfaceChunkBoundsKey& boundsKey,
                                                         std::uint8_t preferredCoarseEdgesMask, bool skipPreferredMask,
                                                         std::uint64_t frameCounter,
                                                         ResolvedBandBTileReference& resolvedOut) noexcept {
    for (unsigned hammingDistance = skipPreferredMask ? 1U : 0U; hammingDistance <= 4U; ++hammingDistance) {
        for (std::uint8_t candidateMask = 0U; candidateMask < 16U; ++candidateMask) {
            if (static_cast<unsigned>(std::popcount(static_cast<unsigned>(candidateMask ^ preferredCoarseEdgesMask))) !=
                hammingDistance) {
                continue;
            }
            const BandBMeshletTileKey candidateKey{boundsKey, candidateMask};
            const auto iterator = tileCache.find(candidateKey);
            if (iterator == tileCache.end()) {
                continue;
            }
            if (iterator->second.tile && iterator->second.tile->valid && iterator->second.tile->eligibleForBandB) {
                iterator->second.lastUsedFrame = frameCounter;
                resolvedOut = ResolvedBandBTileReference{candidateKey, iterator->second.tile};
                return true;
            }
        }
    }
    return false;
}

// Two-pass zero-hole Band B selection with resident fallback for: (0) exact same bounds under any coarseEdgesMask,
// (1) all non-excluded finer children (edge / 2), and (2) atomic coarser parent hold (edge * 2, never overlapping
// excludedLowerBandIndex or excludedUpperBandKeys, suppressing partial siblings to eliminate self-Z-fighting).
inline void collectActiveBandBTilesWithResidentFallback(
    std::span<const PlannedBandBMeshletChunk> plannedChunks, BandBMeshletTileCacheMap& tileCache,
    const ExcludedBandBoundsIndex& excludedLowerBandIndex, const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
    std::uint64_t frameCounter, std::vector<BandBMeshletTileKey>& activeKeySequenceOut,
    std::vector<std::shared_ptr<const CompiledBandBMeshletTile>>& activeTilesOut,
    std::vector<BandBMeshletTileKey>* missingKeysOut) {
    activeKeySequenceOut.clear();
    activeTilesOut.clear();
    activeKeySequenceOut.reserve(plannedChunks.size());
    activeTilesOut.reserve(plannedChunks.size());
    if (missingKeysOut != nullptr) {
        missingKeysOut->clear();
    }

    struct PlannedResolution {
        std::array<ResolvedBandBTileReference, 4U> tiles{};
        std::uint8_t tileCount = 0U;
    };

    std::vector<PlannedResolution> resolutions(plannedChunks.size());
    std::unordered_map<SurfaceChunkBoundsKey, ResolvedBandBTileReference, SurfaceChunkBoundsKeyHash>
        heldParentFallbacks;
    const std::int32_t minimumEdgeMeters = static_cast<std::int32_t>(bandBMinimumChunkEdgeMeters);
    const std::int32_t maximumEdgeMeters = static_cast<std::int32_t>(bandBMaximumChunkEdgeMeters);

    for (std::size_t index = 0U; index < plannedChunks.size(); ++index) {
        const PlannedBandBMeshletChunk& planned = plannedChunks[index];
        if (const auto iterator = tileCache.find(planned.key); iterator != tileCache.end()) {
            iterator->second.lastUsedFrame = frameCounter;
            if (iterator->second.tile && iterator->second.tile->valid && iterator->second.tile->eligibleForBandB) {
                resolutions[index].tiles[0U] = ResolvedBandBTileReference{planned.key, iterator->second.tile};
                resolutions[index].tileCount = 1U;
            }
            continue;
        }
        if (missingKeysOut != nullptr) {
            missingKeysOut->push_back(planned.key);
        }

        ResolvedBandBTileReference sameBoundsFallback{};
        if (findResidentBandBTileForBounds(tileCache, planned.key.boundsKey, planned.key.coarseEdgesMask, true,
                                           frameCounter, sameBoundsFallback)) {
            resolutions[index].tiles[0U] = std::move(sameBoundsFallback);
            resolutions[index].tileCount = 1U;
            continue;
        }

        if (planned.key.boundsKey.edgeMeters >= minimumEdgeMeters * 2) {
            const std::int32_t childEdgeMeters = planned.key.boundsKey.edgeMeters / 2;
            const std::array<SurfaceChunkBoundsKey, 4U> childBounds{{
                {planned.key.boundsKey.westMeters, planned.key.boundsKey.northMeters, childEdgeMeters},
                {planned.key.boundsKey.westMeters + childEdgeMeters, planned.key.boundsKey.northMeters,
                 childEdgeMeters},
                {planned.key.boundsKey.westMeters, planned.key.boundsKey.northMeters + childEdgeMeters,
                 childEdgeMeters},
                {planned.key.boundsKey.westMeters + childEdgeMeters,
                 planned.key.boundsKey.northMeters + childEdgeMeters, childEdgeMeters},
            }};
            bool allNeededChildrenResident = true;
            std::uint8_t foundChildren = 0U;
            for (const SurfaceChunkBoundsKey& childKey : childBounds) {
                if (excludedLowerBandIndex.overlaps(childKey) || excludedUpperBandKeys.contains(childKey)) {
                    continue;
                }
                ResolvedBandBTileReference childReference{};
                if (findResidentBandBTileForBounds(tileCache, childKey, planned.key.coarseEdgesMask, false,
                                                   frameCounter, childReference)) {
                    resolutions[index].tiles[foundChildren++] = std::move(childReference);
                } else {
                    allNeededChildrenResident = false;
                }
            }
            resolutions[index].tileCount = foundChildren;
            if (allNeededChildrenResident && foundChildren > 0U) {
                continue;
            }
        }

        if (planned.key.boundsKey.edgeMeters * 2 <= maximumEdgeMeters) {
            const SurfaceChunkBoundsKey parentBounds = makeBandBParentBoundsKey(planned.key.boundsKey);
            if (!heldParentFallbacks.contains(parentBounds) && !excludedLowerBandIndex.overlaps(parentBounds) &&
                !overlapsUpperBandKeys(parentBounds, excludedUpperBandKeys)) {
                ResolvedBandBTileReference parentReference{};
                if (findResidentBandBTileForBounds(tileCache, parentBounds, 0U, false, frameCounter, parentReference)) {
                    heldParentFallbacks.emplace(parentBounds, std::move(parentReference));
                }
            }
        }
    }

    CoveredThreeBandStaticChunkSet emittedBounds;
    emittedBounds.reserve(plannedChunks.size() * 2U);
    const auto emitReference = [&](const ResolvedBandBTileReference& reference) {
        if (reference.tile && emittedBounds.insert(reference.key.boundsKey).second) {
            activeKeySequenceOut.push_back(reference.key);
            activeTilesOut.push_back(reference.tile);
        }
    };

    const auto findCoarsestHeldStrictAncestor = [&](const SurfaceChunkBoundsKey& boundsKey) noexcept {
        auto coarsestIterator = heldParentFallbacks.end();
        std::int32_t ancestorEdgeMeters = boundsKey.edgeMeters;
        while (ancestorEdgeMeters * 2 <= maximumEdgeMeters) {
            ancestorEdgeMeters *= 2;
            const SurfaceChunkBoundsKey ancestorKey{
                .westMeters = snapBandBQuadtreeCoordinateDown(boundsKey.westMeters, ancestorEdgeMeters),
                .northMeters = snapBandBQuadtreeCoordinateDown(boundsKey.northMeters, ancestorEdgeMeters),
                .edgeMeters = ancestorEdgeMeters,
            };
            if (const auto iterator = heldParentFallbacks.find(ancestorKey); iterator != heldParentFallbacks.end()) {
                coarsestIterator = iterator;
            }
        }
        return coarsestIterator;
    };

    for (std::size_t index = 0U; index < plannedChunks.size(); ++index) {
        const PlannedBandBMeshletChunk& planned = plannedChunks[index];
        if (!heldParentFallbacks.empty()) {
            if (const auto ancestorIterator = findCoarsestHeldStrictAncestor(planned.key.boundsKey);
                ancestorIterator != heldParentFallbacks.end()) {
                emitReference(ancestorIterator->second);
                continue;
            }
        }
        for (std::uint8_t slot = 0U; slot < resolutions[index].tileCount; ++slot) {
            emitReference(resolutions[index].tiles[slot]);
        }
    }
}

inline void evictStaleBandBTileCacheEntries(BandBMeshletTileCacheMap& tileCache) {
    if (tileCache.size() <= bandBMaximumCachedTiles) {
        return;
    }
    std::vector<std::pair<std::uint64_t, BandBMeshletTileKey>> agedKeys;
    agedKeys.reserve(tileCache.size());
    for (const auto& [key, entry] : tileCache) {
        agedKeys.emplace_back(entry.lastUsedFrame, key);
    }
    const std::size_t removeCount = tileCache.size() - bandBMaximumCachedTiles;
    std::nth_element(agedKeys.begin(), agedKeys.begin() + static_cast<std::ptrdiff_t>(removeCount), agedKeys.end(),
                     [](const auto& left, const auto& right) noexcept {
                         return left.first < right.first;
                     });
    for (std::size_t index = 0U; index < removeCount; ++index) {
        tileCache.erase(agedKeys[index].second);
    }
}

} // namespace derivean::render::world::detail
