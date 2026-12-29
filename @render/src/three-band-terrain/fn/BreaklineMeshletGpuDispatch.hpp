#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"
#include "three-band-terrain/fn/InternalBandBFallbackSelection.hpp"
#include "three-band-terrain/fn/InternalThreeBandLiveOverlayOverlap.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "three-band-terrain/fn/UploadThreeBandGpuBuffers.hpp"
#include "three-band-terrain/schema/BreaklineMeshletBatchUniforms.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace derivean::render::world::detail {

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

inline void buildMissingBandBTileCacheEntries(std::span<const BandBMeshletTileKey> missingKeys,
                                              const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                              const engine::surfaceExplorer::SurfaceRelief& relief,
                                              double planetRadiusMeters, core::WorkQueue* workQueue,
                                              bool allowProgressiveStreaming, bool initialWarmupCompleted,
                                              std::uint64_t frameCounter, BandBMeshletTileCacheMap& tileCache,
                                              std::size_t& remainingUnbuiltTileCountOut) {
    const std::uint32_t frameBudget =
        allowProgressiveStreaming
            ? (initialWarmupCompleted ? bandBSteadyBuildBudgetPerFrame : bandBWarmupBuildBudgetPerFrame)
            : static_cast<std::uint32_t>(missingKeys.size());
    const std::size_t buildCount = std::min<std::size_t>(missingKeys.size(), static_cast<std::size_t>(frameBudget));
    remainingUnbuiltTileCountOut = missingKeys.size() - buildCount;
    std::vector<CompiledBandBMeshletTile> builtTiles(buildCount);
    const auto buildOne = [&](std::size_t index) {
        builtTiles[index] = buildBandBMeshletTile(missingKeys[index], explorer, relief, planetRadiusMeters);
    };
    if (workQueue != nullptr && buildCount > 1U) {
        workQueue->runBatch(buildCount, buildOne);
    } else {
        for (std::size_t index = 0U; index < buildCount; ++index) {
            buildOne(index);
        }
    }
    for (std::size_t index = 0U; index < buildCount; ++index) {
        const auto& boundsKey = missingKeys[index].boundsKey;
        const double edgeMeters = static_cast<double>(boundsKey.edgeMeters);
        const double padMeters = 2.0 * (edgeMeters / static_cast<double>(bandBGridPointsPerSide - 1U));
        const ThreeBandIncandescentOverlayFlags incandescentFlags = detectChartBoundsIncandescentLiveOverlays(
            explorer, relief, planetRadiusMeters,
            {static_cast<double>(boundsKey.westMeters) - padMeters,
             static_cast<double>(boundsKey.northMeters) - padMeters},
            {static_cast<double>(boundsKey.westMeters) + edgeMeters + padMeters,
             static_cast<double>(boundsKey.northMeters) + edgeMeters + padMeters});
        tileCache[missingKeys[index]] = CachedBandBMeshletEntry{
            .tile = std::make_shared<CompiledBandBMeshletTile>(std::move(builtTiles[index])),
            .lastUsedFrame = frameCounter,
            .bakedWithIncandescentLiveBolide = incandescentFlags.hasIncandescentLiveBolide,
            .bakedWithIncandescentLiveSeismic = incandescentFlags.hasIncandescentLiveSeismic,
        };
    }
    evictStaleBandBTileCacheEntries(tileCache);
}

// Returns true when activeKeySequence is an exact draw-time subset of lastUploadedKeySequence after excluding Band A
// covered tiles (avoiding full multi-megabyte Band B GPU re-uploads every frame while Band A streams in).
[[nodiscard]] inline bool canReuseCommittedBandBUploadWithLowerBandMask(
    std::span<const BandBMeshletTileKey> activeKeySequence,
    std::span<const BandBMeshletTileKey> lastUploadedKeySequence,
    const ExcludedBandBoundsIndex& excludedLowerBandIndex) noexcept {
    if (activeKeySequence.empty() || activeKeySequence.size() >= lastUploadedKeySequence.size() ||
        activeKeySequence.size() * 2U < lastUploadedKeySequence.size()) {
        return false;
    }
    std::unordered_set<BandBMeshletTileKey, BandBMeshletTileKeyHash> activeKeySet;
    activeKeySet.reserve(activeKeySequence.size() * 2U);
    for (const BandBMeshletTileKey& activeKey : activeKeySequence) {
        activeKeySet.insert(activeKey);
    }
    std::size_t matchedActiveCount = 0U;
    for (const BandBMeshletTileKey& uploadedKey : lastUploadedKeySequence) {
        if (activeKeySet.contains(uploadedKey)) {
            ++matchedActiveCount;
        } else if (!excludedLowerBandIndex.overlaps(uploadedKey.boundsKey)) {
            return false;
        }
    }
    return matchedActiveCount == activeKeySet.size();
}

struct BreaklineMeshletDrawBatch {
    SurfaceChunkBoundsKey boundsKey{};
    std::uint32_t firstVertex = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
    std::uint32_t shellBlockIndex = 0xFFFFFFFFU;
};

[[nodiscard]] inline bool stageAndUploadActiveBandBTiles(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    std::span<const std::shared_ptr<const CompiledBandBMeshletTile>> activeTiles,
    std::vector<BreaklineMeshletGpuVertex>& stagedVertices, std::vector<std::uint16_t>& stagedIndices,
    std::vector<engine::breaklineMeshlets::CompiledStratigraphicShellBlock>& stagedShellBlocks,
    std::vector<BreaklineMeshletDrawBatch>& activeDrawBatchesOut, std::size_t& activeTriangleCountOut,
    std::size_t& activeShellBlockCountOut, std::size_t& uploadedBytesOut, SDL_GPUBuffer*& vertexStorageBufferInOut,
    std::uint32_t& vertexCapacityBytesInOut, SDL_GPUBuffer*& indexBufferInOut, std::uint32_t& indexCapacityBytesInOut,
    SDL_GPUBuffer*& shellBlocksStorageBufferInOut, std::uint32_t& shellBlockCapacityBytesInOut,
    SDL_GPUTransferBuffer*& uploadTransferBufferInOut, std::uint32_t& uploadTransferCapacityBytesInOut) {
    stagedVertices.clear();
    stagedIndices.clear();
    stagedShellBlocks.clear();
    activeDrawBatchesOut.clear();
    activeTriangleCountOut = activeShellBlockCountOut = uploadedBytesOut = 0U;

    for (const auto& tile : activeTiles) {
        const auto baseVertex = static_cast<std::uint32_t>(stagedVertices.size());
        const auto baseIndex = static_cast<std::uint32_t>(stagedIndices.size());
        std::uint32_t shellBlockIndex = bandBInvalidShellBlockIndex;
        if (tile->hasActiveShellBlock && stagedShellBlocks.size() < static_cast<std::size_t>(bandBMaximumShellBlocks)) {
            shellBlockIndex = static_cast<std::uint32_t>(stagedShellBlocks.size());
            stagedShellBlocks.push_back(tile->stratigraphicShellBlock);
        }
        stagedVertices.insert(stagedVertices.end(), tile->vertices.begin(), tile->vertices.end());
        stagedIndices.insert(stagedIndices.end(), tile->paddedIndices.begin(), tile->paddedIndices.end());
        activeDrawBatchesOut.push_back(BreaklineMeshletDrawBatch{
            tile->key.boundsKey, baseVertex, baseIndex, tile->triangleIndexCount, shellBlockIndex});
        activeTriangleCountOut += static_cast<std::size_t>(tile->triangleIndexCount / 3U);
    }
    activeShellBlockCountOut = stagedShellBlocks.size();
    if (stagedShellBlocks.empty()) {
        stagedShellBlocks.emplace_back();
    }
    if (stagedVertices.empty() || stagedIndices.empty()) {
        return true;
    }

    const auto vertexBytes = std::as_bytes(std::span<const BreaklineMeshletGpuVertex>{stagedVertices});
    const auto indexBytes = std::as_bytes(std::span<const std::uint16_t>{stagedIndices});
    const auto shellBytes =
        std::as_bytes(std::span<const engine::breaklineMeshlets::CompiledStratigraphicShellBlock>{stagedShellBlocks});
    const std::array<GpuBufferUploadSlice, 3U> uploadSlices{{
        {SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexBytes, &vertexStorageBufferInOut, &vertexCapacityBytesInOut},
        {SDL_GPU_BUFFERUSAGE_INDEX, indexBytes, &indexBufferInOut, &indexCapacityBytesInOut},
        {SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, shellBytes, &shellBlocksStorageBufferInOut,
         &shellBlockCapacityBytesInOut},
    }};
    if (!ensureAndUploadGpuBufferBatch(device, commandBuffer, uploadSlices, uploadTransferBufferInOut,
                                       uploadTransferCapacityBytesInOut)) {
        activeDrawBatchesOut.clear();
        activeTriangleCountOut = activeShellBlockCountOut = 0U;
        return false;
    }
    uploadedBytesOut = vertexBytes.size() + indexBytes.size() + shellBytes.size();
    return true;
}

inline void issueBreaklineMeshletIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              SDL_GPUBuffer* vertexStorageBuffer, SDL_GPUBuffer* indexBuffer,
                                              const PlanetSurfaceUniforms& passUniforms,
                                              std::span<const BreaklineMeshletDrawBatch> drawBatches,
                                              const ExcludedBandBoundsIndex* excludedLowerBandIndex = nullptr) noexcept {
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    for (const BreaklineMeshletDrawBatch& batch : drawBatches) {
        if (excludedLowerBandIndex != nullptr && excludedLowerBandIndex->overlaps(batch.boundsKey)) {
            continue;
        }
        const BreaklineMeshletBatchUniforms batchUniforms{batch.firstVertex, batch.shellBlockIndex, 0U, 0U};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void issueBreaklineMeshletOpaqueDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* pipeline,
    SDL_GPUBuffer* vertexStorageBuffer, SDL_GPUBuffer* indexBuffer, SDL_GPUBuffer* shellBlocksStorageBuffer,
    std::span<const BreaklineMeshletDrawBatch> drawBatches, const PlanetSurfaceUniforms& surfaceUniforms,
    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const MagmaCrustShaderUniforms& magmaCrustUniforms, const CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const SurfaceLightingClipmap* surfaceClipmap, const VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const AtmosphereLookupTextures* atmosphereLookupTextures, const CascadeShadowRenderer* cascadeShadowRenderer,
    const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    const ExcludedBandBoundsIndex* excludedLowerBandIndex = nullptr) noexcept {
    if (pipeline == nullptr || drawBatches.empty() || vertexStorageBuffer == nullptr || indexBuffer == nullptr ||
        shellBlocksStorageBuffer == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) { surfaceClipmap->bind(renderPass); }
    if (volumetricCloudNoise != nullptr) { volumetricCloudNoise->bind(renderPass, 3U); }
    if (atmosphereLookupTextures != nullptr) { atmosphereLookupTextures->bind(renderPass, 5U); }
    if (cascadeShadowRenderer != nullptr) { cascadeShadowRenderer->bindShadowMap(renderPass, 8U); }
    if (screenSpaceOcclusion != nullptr) { screenSpaceOcclusion->bind(renderPass, 9U); }
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &shellBlocksStorageBuffer, 1U);
    const AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
    issueBreaklineMeshletIndexedDraws(renderPass, commandBuffer, vertexStorageBuffer, indexBuffer, surfaceUniforms,
                                      drawBatches, excludedLowerBandIndex);
}

} // namespace derivean::render::world::detail
