#pragma once

#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricBrickFallback.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBatchUniforms.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuBrickSlot.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

// Atomically marks a static chunk covered only when 100% of its vertical bricks (or a resident same-bounds/child/
// atomic-parent Band A fallback) are resident on CPU and GPU. Camera draws and coveredStaticChunkKeys strictly exclude
// shadow-only chunks outside cameraOwnedKeys so Band A and Band B never Z-fight in the foreground.
inline void collectAtomicCoveredVolumetricBricks(
    std::span<const PlannedVolumetricStaticChunk> plannedStaticChunks,
    const VolumetricChunkPlanCacheMap& chunkPlanCache,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    VolumetricTerrainGpuArenaState& gpuArena, const PlanetSurfaceUniforms& surfaceUniforms,
    std::uint64_t currentFrameNumber, const CoveredChunkSet* cameraOwnedKeys,
    const CoveredChunkSet* nonCameraBandOwnedKeys, CoveredChunkSet& coveredChunksOut,
    std::vector<VolumetricTerrainGpuBrickSlot>& coveredSlotsOut,
    std::vector<VolumetricTerrainGpuBrickSlot>& cameraVisibleSlotsOut, std::size_t& visibleTriangleCountOut) {
    coveredChunksOut.clear();
    coveredSlotsOut.clear();
    cameraVisibleSlotsOut.clear();
    visibleTriangleCountOut = 0U;

    using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey;
    using engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash;

    struct ResolvedChunkSelection {
        bool resident = false;
        std::vector<VolumetricTerrainBrickKey> brickKeys;
    };

    std::vector<ResolvedChunkSelection> selections(plannedStaticChunks.size());
    std::unordered_map<SurfaceChunkBoundsKey, std::vector<VolumetricTerrainBrickKey>, SurfaceChunkBoundsKeyHash>
        heldParentFallbacks;

    for (std::size_t index = 0U; index < plannedStaticChunks.size(); ++index) {
        const PlannedVolumetricStaticChunk& chunk = plannedStaticChunks[index];
        if (chunk.brickKeys.empty()) {
            continue;
        }
        if (resolveVolumetricChunkExactOrSameBoundsOrChildren(chunk, chunkPlanCache, brickCache, gpuArena,
                                                              currentFrameNumber, selections[index].brickKeys)) {
            selections[index].resident = true;
            continue;
        }
        const bool isCameraOwned = cameraOwnedKeys == nullptr || cameraOwnedKeys->contains(chunk.chunkBoundsKey);
        if (!isCameraOwned || cameraOwnedKeys == nullptr) {
            continue;
        }
        const SurfaceChunkBoundsKey parentKey = makeVolumetricParentBoundsKey(chunk.chunkBoundsKey);
        if (heldParentFallbacks.contains(parentKey)) {
            continue;
        }
        SurfaceChunkBoundsKey resolvedParentKey{};
        std::vector<VolumetricTerrainBrickKey> parentBrickKeys;
        if (findResidentVolumetricParentFallback(chunk.chunkBoundsKey, nonCameraBandOwnedKeys, chunkPlanCache,
                                                 brickCache, gpuArena, currentFrameNumber, resolvedParentKey,
                                                 parentBrickKeys)) {
            heldParentFallbacks.emplace(resolvedParentKey, std::move(parentBrickKeys));
        }
    }

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);

    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> emittedShadowBrickKeys;
    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> emittedCameraBrickKeys;
    emittedShadowBrickKeys.reserve(gpuArena.residentBricks.size());
    emittedCameraBrickKeys.reserve(gpuArena.residentBricks.size());
    coveredSlotsOut.reserve(plannedStaticChunks.size() * 2U);
    cameraVisibleSlotsOut.reserve(plannedStaticChunks.size() * 2U);

    const auto emitBrickKeys = [&](std::span<const VolumetricTerrainBrickKey> brickKeys, bool emitForCamera) {
        for (const VolumetricTerrainBrickKey& brickKey : brickKeys) {
            const auto iterator = gpuArena.residentBricks.find(brickKey);
            if (iterator == gpuArena.residentBricks.end() || iterator->second.indexCount < 3U) {
                continue;
            }
            const VolumetricTerrainGpuBrickSlot& slot = iterator->second;
            if (emittedShadowBrickKeys.insert(brickKey).second) {
                coveredSlotsOut.push_back(slot);
            }
            if (emitForCamera && emittedCameraBrickKeys.insert(brickKey).second &&
                isVolumetricCurvedBoxVisibleInFrustum(slot.minimumCurvedMeters, slot.maximumCurvedMeters, eyeMeters,
                                                      cameraPlanes, cameraPlaneCount)) {
                cameraVisibleSlotsOut.push_back(slot);
                visibleTriangleCountOut += static_cast<std::size_t>(slot.indexCount / 3U);
            }
        }
    };

    const std::int32_t maximumEdgeMeters =
        static_cast<std::int32_t>(engine::surfaceVolumetricTerrain::volumetricMaximumBrickEdgeMeters);
    const auto findCoarsestHeldStrictAncestor = [&](const SurfaceChunkBoundsKey& boundsKey) noexcept {
        auto coarsestIterator = heldParentFallbacks.end();
        std::int32_t ancestorEdgeMeters = boundsKey.edgeMeters;
        while (ancestorEdgeMeters * 2 <= maximumEdgeMeters) {
            ancestorEdgeMeters *= 2;
            const SurfaceChunkBoundsKey ancestorKey{
                .westMeters = snapVolumetricQuadtreeCoordinateDown(boundsKey.westMeters, ancestorEdgeMeters),
                .northMeters = snapVolumetricQuadtreeCoordinateDown(boundsKey.northMeters, ancestorEdgeMeters),
                .edgeMeters = ancestorEdgeMeters,
            };
            if (const auto iterator = heldParentFallbacks.find(ancestorKey); iterator != heldParentFallbacks.end()) {
                coarsestIterator = iterator;
            }
        }
        return coarsestIterator;
    };

    for (std::size_t index = 0U; index < plannedStaticChunks.size(); ++index) {
        const PlannedVolumetricStaticChunk& chunk = plannedStaticChunks[index];
        const bool isCameraOwned = cameraOwnedKeys == nullptr || cameraOwnedKeys->contains(chunk.chunkBoundsKey);
        if (isCameraOwned && !heldParentFallbacks.empty()) {
            if (const auto ancestorIterator = findCoarsestHeldStrictAncestor(chunk.chunkBoundsKey);
                ancestorIterator != heldParentFallbacks.end()) {
                coveredChunksOut.insert(chunk.chunkBoundsKey);
                emitBrickKeys(ancestorIterator->second, true);
                continue;
            }
        }
        if (!selections[index].resident) {
            continue;
        }
        if (isCameraOwned) {
            coveredChunksOut.insert(chunk.chunkBoundsKey);
        }
        emitBrickKeys(selections[index].brickKeys, isCameraOwned);
    }
}

inline void issueIndexedVolumetricBrickDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const VolumetricTerrainGpuArenaState& gpuArena,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             std::span<const VolumetricTerrainGpuBrickSlot> candidateSlots,
                                             bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (candidateSlots.empty() || gpuArena.vertexStorageBuffer == nullptr || gpuArena.indexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount =
            extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane, frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &gpuArena.vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{gpuArena.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const VolumetricTerrainGpuBrickSlot& slot : candidateSlots) {
        if (filterAgainstPassFrustum &&
            !isVolumetricCurvedBoxVisibleInFrustum(slot.minimumCurvedMeters, slot.maximumCurvedMeters, eyeMeters,
                                                   frustumPlanes, planeCount)) {
            continue;
        }
        const VolumetricTerrainBatchUniforms batchUniforms{.baseVertexOffset = slot.firstVertex};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, slot.indexCount, 1U, slot.firstIndex, 0, 0U);
    }
}

inline void issueVolumetricTerrainOpaqueDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* pipeline,
    const VolumetricTerrainGpuArenaState& gpuArena, std::span<const VolumetricTerrainGpuBrickSlot> drawableBricks,
    const PlanetSurfaceUniforms& surfaceUniforms, const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const MagmaCrustShaderUniforms& magmaCrustUniforms, const CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const SurfaceLightingClipmap* surfaceClipmap, const VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const AtmosphereLookupTextures* atmosphereLookupTextures, const CascadeShadowRenderer* cascadeShadowRenderer,
    const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion) noexcept {
    if (pipeline == nullptr || drawableBricks.empty()) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 8U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 9U);
    }
    const AtmosphereLookupSamplingUniforms resolvedLookupUniforms =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookupUniforms, sizeof(resolvedLookupUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    issueIndexedVolumetricBrickDraws(renderPass, commandBuffer, gpuArena, surfaceUniforms, drawableBricks, false, true);
}

} // namespace derivean::render::world::detail
