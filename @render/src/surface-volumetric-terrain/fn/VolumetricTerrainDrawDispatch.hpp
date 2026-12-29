#pragma once

#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"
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
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

using CoveredChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Atomically marks a static chunk covered only when 100% of its planned vertical bricks are resident in the CPU cache
// and every non-empty brick is uploaded to the GPU arena, preventing holes or Pass-1 heightfield Z-fighting.
inline void collectAtomicCoveredVolumetricBricks(
    std::span<const PlannedVolumetricStaticChunk> plannedStaticChunks,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    const VolumetricTerrainGpuArenaState& gpuArena, const PlanetSurfaceUniforms& surfaceUniforms,
    CoveredChunkSet& coveredChunksOut, std::vector<VolumetricTerrainGpuBrickSlot>& coveredSlotsOut,
    std::vector<VolumetricTerrainGpuBrickSlot>& cameraVisibleSlotsOut, std::size_t& visibleTriangleCountOut) {
    coveredChunksOut.clear();
    coveredSlotsOut.clear();
    cameraVisibleSlotsOut.clear();
    visibleTriangleCountOut = 0U;

    std::unordered_set<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey,
                       engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash>
        emittedBrickKeys;
    emittedBrickKeys.reserve(gpuArena.residentBricks.size());
    coveredSlotsOut.reserve(plannedStaticChunks.size() * 2U);

    for (const PlannedVolumetricStaticChunk& chunk : plannedStaticChunks) {
        if (chunk.brickKeys.empty()) {
            continue;
        }
        bool chunkCompletelyResident = true;
        for (const auto& brickKey : chunk.brickKeys) {
            const auto brickMesh = brickCache.findResidentBrick(brickKey);
            if (!brickMesh || !brickMesh->valid) {
                chunkCompletelyResident = false;
                break;
            }
            if (!brickMesh->empty && !gpuArena.residentBricks.contains(brickKey)) {
                chunkCompletelyResident = false;
                break;
            }
        }
        if (!chunkCompletelyResident) {
            continue;
        }
        coveredChunksOut.insert(chunk.chunkBoundsKey);
        for (const auto& brickKey : chunk.brickKeys) {
            if (!emittedBrickKeys.insert(brickKey).second) {
                continue;
            }
            if (const auto iterator = gpuArena.residentBricks.find(brickKey);
                iterator != gpuArena.residentBricks.end() && iterator->second.indexCount >= 3U) {
                coveredSlotsOut.push_back(iterator->second);
            }
        }
    }

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);
    cameraVisibleSlotsOut.reserve(coveredSlotsOut.size());
    for (const VolumetricTerrainGpuBrickSlot& slot : coveredSlotsOut) {
        if (isVolumetricCurvedBoxVisibleInFrustum(slot.minimumCurvedMeters, slot.maximumCurvedMeters, eyeMeters,
                                                  cameraPlanes, cameraPlaneCount)) {
            cameraVisibleSlotsOut.push_back(slot);
            visibleTriangleCountOut += static_cast<std::size_t>(slot.indexCount / 3U);
        }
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
    const AtmosphereLookupTextures* atmosphereLookupTextures, const SurfaceDetailTextures* surfaceDetailTextures,
    const CascadeShadowRenderer* cascadeShadowRenderer,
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
    if (surfaceDetailTextures != nullptr) {
        surfaceDetailTextures->bind(renderPass, 8U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 10U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 11U);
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
