#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

using CoveredChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

[[nodiscard]] inline std::int32_t snapVolumetricQuadtreeCoordinateDown(std::int32_t coordinateMeters,
                                                                       std::int32_t edgeMeters) noexcept {
    const std::int32_t remainderMeters = coordinateMeters % edgeMeters;
    return coordinateMeters - remainderMeters - (remainderMeters < 0 ? edgeMeters : 0);
}

[[nodiscard]] inline SurfaceChunkBoundsKey makeVolumetricParentBoundsKey(
    const SurfaceChunkBoundsKey& boundsKey) noexcept {
    const std::int32_t parentEdgeMeters = boundsKey.edgeMeters * 2;
    return SurfaceChunkBoundsKey{
        .westMeters = snapVolumetricQuadtreeCoordinateDown(boundsKey.westMeters, parentEdgeMeters),
        .northMeters = snapVolumetricQuadtreeCoordinateDown(boundsKey.northMeters, parentEdgeMeters),
        .edgeMeters = parentEdgeMeters,
    };
}

[[nodiscard]] inline bool areVolumetricBrickKeysResident(
    const std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& candidateKeys,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    VolumetricTerrainGpuArenaState& gpuArena, std::uint64_t currentFrameNumber) noexcept {
    if (candidateKeys.empty()) {
        return false;
    }
    for (const auto& brickKey : candidateKeys) {
        const auto brickMesh = brickCache.findResidentBrick(brickKey);
        if (!brickMesh) {
            const auto gpuIterator = gpuArena.residentBricks.find(brickKey);
            if (gpuIterator != gpuArena.residentBricks.end() && gpuIterator->second.staleContent) {
                continue;
            }
            return false;
        }
        if (!brickMesh->valid) {
            return false;
        }
        if (!brickMesh->empty && !gpuArena.residentBricks.contains(brickKey)) {
            return false;
        }
    }
    for (const auto& brickKey : candidateKeys) {
        if (const auto iterator = gpuArena.residentBricks.find(brickKey); iterator != gpuArena.residentBricks.end()) {
            iterator->second.lastUsedFrame = currentFrameNumber;
        }
    }
    return true;
}

[[nodiscard]] inline bool findResidentVolumetricColumnWithAnyMask(
    const SurfaceChunkBoundsKey& boundsKey, std::int64_t minimumSlabIndex, std::int64_t maximumSlabIndex,
    std::uint8_t preferredCoarseEdgesMask,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    VolumetricTerrainGpuArenaState& gpuArena, std::uint64_t currentFrameNumber,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& resolvedKeysOut) {
    if (minimumSlabIndex > maximumSlabIndex || boundsKey.edgeMeters <= 0) {
        return false;
    }
    std::array<std::uint8_t, 16U> orderedMasks{};
    std::size_t maskWriteCursor = 0U;
    for (unsigned hammingDistance = 0U; hammingDistance <= 4U; ++hammingDistance) {
        for (std::uint8_t candidateMask = 0U; candidateMask < 16U; ++candidateMask) {
            if (static_cast<unsigned>(std::popcount(static_cast<unsigned>(candidateMask ^ preferredCoarseEdgesMask))) ==
                hammingDistance) {
                orderedMasks[maskWriteCursor++] = candidateMask;
            }
        }
    }

    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> candidateKeys;
    candidateKeys.reserve(static_cast<std::size_t>(maximumSlabIndex - minimumSlabIndex + 1));
    for (const std::uint8_t candidateMask : orderedMasks) {
        const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey probeKey{
            boundsKey.westMeters,  static_cast<std::int32_t>(minimumSlabIndex * boundsKey.edgeMeters),
            boundsKey.northMeters, static_cast<std::uint32_t>(boundsKey.edgeMeters),
            candidateMask,
        };
        if (!brickCache.findResidentBrick(probeKey) && !gpuArena.residentBricks.contains(probeKey)) {
            continue;
        }
        candidateKeys.clear();
        for (std::int64_t slabIndex = minimumSlabIndex; slabIndex <= maximumSlabIndex; ++slabIndex) {
            candidateKeys.push_back(engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey{
                boundsKey.westMeters,
                static_cast<std::int32_t>(slabIndex * boundsKey.edgeMeters),
                boundsKey.northMeters,
                static_cast<std::uint32_t>(boundsKey.edgeMeters),
                candidateMask,
            });
        }
        if (areVolumetricBrickKeysResident(candidateKeys, brickCache, gpuArena, currentFrameNumber)) {
            resolvedKeysOut.insert(resolvedKeysOut.end(), candidateKeys.begin(), candidateKeys.end());
            return true;
        }
    }
    return false;
}

// Resolves a Band A chunk without holes during walking/flight by checking: (0) exact desired mask, (1) the exact same
// bounds under any already-resident coarseEdgesMask, and (2) all four already-resident finer children (edge / 2).
[[nodiscard]] inline bool resolveVolumetricChunkExactOrSameBoundsOrChildren(
    const PlannedVolumetricStaticChunk& chunk, const VolumetricChunkPlanCacheMap& chunkPlanCache,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    VolumetricTerrainGpuArenaState& gpuArena, std::uint64_t currentFrameNumber,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& resolvedKeysOut) {
    resolvedKeysOut.clear();
    if (chunk.brickKeys.empty()) {
        return false;
    }
    if (areVolumetricBrickKeysResident(chunk.brickKeys, brickCache, gpuArena, currentFrameNumber)) {
        resolvedKeysOut = chunk.brickKeys;
        return true;
    }

    const std::uint8_t preferredMask = chunk.brickKeys.front().coarseEdgesMask;
    const std::int64_t minimumSlabIndex =
        static_cast<std::int64_t>(chunk.brickKeys.front().originElevationMeters) / chunk.chunkBoundsKey.edgeMeters;
    const std::int64_t maximumSlabIndex =
        static_cast<std::int64_t>(chunk.brickKeys.back().originElevationMeters) / chunk.chunkBoundsKey.edgeMeters;
    if (findResidentVolumetricColumnWithAnyMask(chunk.chunkBoundsKey, minimumSlabIndex, maximumSlabIndex, preferredMask,
                                                brickCache, gpuArena, currentFrameNumber, resolvedKeysOut)) {
        return true;
    }

    const std::int32_t minimumEdge =
        static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMinimumBrickEdgeMeters);
    if (chunk.chunkBoundsKey.edgeMeters < minimumEdge * 2) {
        return false;
    }
    const std::int32_t childEdgeMeters = chunk.chunkBoundsKey.edgeMeters / 2;
    const std::array<SurfaceChunkBoundsKey, 4U> childBounds{{
        {chunk.chunkBoundsKey.westMeters, chunk.chunkBoundsKey.northMeters, childEdgeMeters},
        {chunk.chunkBoundsKey.westMeters + childEdgeMeters, chunk.chunkBoundsKey.northMeters, childEdgeMeters},
        {chunk.chunkBoundsKey.westMeters, chunk.chunkBoundsKey.northMeters + childEdgeMeters, childEdgeMeters},
        {chunk.chunkBoundsKey.westMeters + childEdgeMeters, chunk.chunkBoundsKey.northMeters + childEdgeMeters,
         childEdgeMeters},
    }};
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> combinedChildKeys;
    for (const SurfaceChunkBoundsKey& childKey : childBounds) {
        const auto planIterator = chunkPlanCache.find(childKey);
        if (planIterator == chunkPlanCache.end() || !planIterator->second.valid) {
            return false;
        }
        if (!findResidentVolumetricColumnWithAnyMask(childKey, planIterator->second.minimumSlabIndex,
                                                     planIterator->second.maximumSlabIndex, preferredMask, brickCache,
                                                     gpuArena, currentFrameNumber, combinedChildKeys)) {
            return false;
        }
    }
    resolvedKeysOut = std::move(combinedChildKeys);
    return true;
}

[[nodiscard]] inline bool findResidentVolumetricParentFallback(
    const SurfaceChunkBoundsKey& childBoundsKey, const CoveredChunkSet* nonCameraBandOwnedKeys,
    const VolumetricChunkPlanCacheMap& chunkPlanCache,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    VolumetricTerrainGpuArenaState& gpuArena, std::uint64_t currentFrameNumber, SurfaceChunkBoundsKey& parentBoundsOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& parentBrickKeysOut) {
    parentBrickKeysOut.clear();
    const std::int32_t maximumEdge =
        static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMaximumBrickEdgeMeters);
    if (nonCameraBandOwnedKeys == nullptr || childBoundsKey.edgeMeters * 2 > maximumEdge) {
        return false;
    }
    parentBoundsOut = makeVolumetricParentBoundsKey(childBoundsKey);
    if (nonCameraBandOwnedKeys->contains(parentBoundsOut)) {
        return false;
    }
    const std::int32_t childEdgeMeters = childBoundsKey.edgeMeters;
    const std::array<SurfaceChunkBoundsKey, 4U> siblingQuadrants{{
        {parentBoundsOut.westMeters, parentBoundsOut.northMeters, childEdgeMeters},
        {parentBoundsOut.westMeters + childEdgeMeters, parentBoundsOut.northMeters, childEdgeMeters},
        {parentBoundsOut.westMeters, parentBoundsOut.northMeters + childEdgeMeters, childEdgeMeters},
        {parentBoundsOut.westMeters + childEdgeMeters, parentBoundsOut.northMeters + childEdgeMeters, childEdgeMeters},
    }};
    for (const SurfaceChunkBoundsKey& quadrant : siblingQuadrants) {
        if (nonCameraBandOwnedKeys->contains(quadrant)) {
            return false;
        }
    }
    const auto planIterator = chunkPlanCache.find(parentBoundsOut);
    if (planIterator == chunkPlanCache.end() || !planIterator->second.valid) {
        return false;
    }
    return findResidentVolumetricColumnWithAnyMask(parentBoundsOut, planIterator->second.minimumSlabIndex,
                                                   planIterator->second.maximumSlabIndex, 0U, brickCache, gpuArena,
                                                   currentFrameNumber, parentBrickKeysOut);
}

} // namespace derivean::render::world::detail
