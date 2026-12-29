#pragma once

#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBatchUniforms.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "three-band-terrain/schema/BreaklineMeshletBatchUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::terrainTileManager::detail {

inline void issueVolumetricIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        const TerrainTileGpuArenaState::VolumetricSolidArena& volumetricArena,
                                        const world::PlanetSurfaceUniforms& passUniforms,
                                        std::span<const TerrainTileDrawBatches::VolumetricDrawBatch> batches,
                                        bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (batches.empty() || volumetricArena.vertexStorageBuffer == nullptr || volumetricArena.indexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount = world::extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane,
                                                               frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_GPUBuffer* vertexStorageBuffer = volumetricArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{volumetricArena.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : batches) {
        if (filterAgainstPassFrustum &&
            !world::isVolumetricCurvedBoxVisibleInFrustum(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, frustumPlanes, planeCount)) {
            continue;
        }
        const world::VolumetricTerrainBatchUniforms batchUniforms{.baseVertexOffset = batch.firstVertex};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void issueMeshletIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                     const TerrainTileGpuArenaState::MeshletSolidArena& meshletArena,
                                     const world::PlanetSurfaceUniforms& passUniforms,
                                     std::span<const TerrainTileDrawBatches::MeshletDrawBatch> batches,
                                     bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (batches.empty() || meshletArena.vertexStorageBuffer == nullptr || meshletArena.indexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount = world::extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane,
                                                               frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_GPUBuffer* vertexStorageBuffer = meshletArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{meshletArena.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const TerrainTileDrawBatches::MeshletDrawBatch& batch : batches) {
        if (filterAgainstPassFrustum && batch.hasCurvedBounds &&
            !world::isVolumetricCurvedBoxVisibleInFrustum(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, frustumPlanes, planeCount)) {
            continue;
        }
        const world::BreaklineMeshletBatchUniforms batchUniforms{batch.firstVertex, batch.shellBlockIndex, 0U, 0U};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void recordTerrainTileDepthDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        SDL_GPUGraphicsPipeline* volumetricDepthPipeline,
                                        SDL_GPUGraphicsPipeline* meshletDepthPipeline,
                                        const TerrainTileGpuArenaState& gpuArenas,
                                        const TerrainTileDrawBatches& drawBatches,
                                        const world::PlanetSurfaceUniforms& passUniforms,
                                        world::SurfaceDepthPassMode depthPassMode) noexcept {
    const bool isShadowCascade = depthPassMode == world::SurfaceDepthPassMode::ShadowCascade;
    if (volumetricDepthPipeline != nullptr) {
        const auto volumetricSlots =
            isShadowCascade ? std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.shadowVolumetricBatches}
                            : std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.cameraVolumetricBatches};
        if (!volumetricSlots.empty()) {
            SDL_BindGPUGraphicsPipeline(renderPass, volumetricDepthPipeline);
            issueVolumetricIndexedDraws(renderPass, commandBuffer, gpuArenas.volumetricArena, passUniforms,
                                        volumetricSlots, isShadowCascade, false);
        }
    }
    if (meshletDepthPipeline != nullptr && !drawBatches.meshletBatches.empty()) {
        SDL_BindGPUGraphicsPipeline(renderPass, meshletDepthPipeline);
        issueMeshletIndexedDraws(renderPass, commandBuffer, gpuArenas.meshletArena, passUniforms,
                                 drawBatches.meshletBatches, isShadowCascade, false);
    }
}

inline void recordTerrainTileOpaqueDraws(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUGraphicsPipeline* volumetricOpaquePipeline, SDL_GPUGraphicsPipeline* meshletOpaquePipeline,
    SDL_GPUGraphicsPipeline* opaqueFluidPipeline, const TerrainTileGpuArenaState& gpuArenas,
    const TerrainTileDrawBatches& drawBatches, const archetypeFluid::detail::FluidFallbackSamplersAndTextures& fallbacks,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::SurfaceDetailTextures* surfaceDetailTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion) noexcept {
    const world::AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : world::AtmosphereLookupSamplingUniforms{};

    if (volumetricOpaquePipeline != nullptr && !drawBatches.cameraVolumetricBatches.empty() &&
        gpuArenas.volumetricArena.vertexStorageBuffer != nullptr && gpuArenas.volumetricArena.indexBuffer != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, volumetricOpaquePipeline);
        if (surfaceClipmap != nullptr) { surfaceClipmap->bind(renderPass); }
        if (volumetricCloudNoise != nullptr) { volumetricCloudNoise->bind(renderPass, 3U); }
        if (atmosphereLookupTextures != nullptr) { atmosphereLookupTextures->bind(renderPass, 5U); }
        if (surfaceDetailTextures != nullptr) { surfaceDetailTextures->bind(renderPass, 8U); }
        if (cascadeShadowRenderer != nullptr) { cascadeShadowRenderer->bindShadowMap(renderPass, 10U); }
        if (screenSpaceOcclusion != nullptr) { screenSpaceOcclusion->bind(renderPass, 11U); }
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
        issueVolumetricIndexedDraws(renderPass, commandBuffer, gpuArenas.volumetricArena, surfaceUniforms,
                                    drawBatches.cameraVolumetricBatches, false, true);
    }

    if (meshletOpaquePipeline != nullptr && !drawBatches.meshletBatches.empty() &&
        gpuArenas.meshletArena.vertexStorageBuffer != nullptr && gpuArenas.meshletArena.indexBuffer != nullptr &&
        gpuArenas.meshletArena.shellBlocksStorageBuffer != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, meshletOpaquePipeline);
        if (surfaceClipmap != nullptr) { surfaceClipmap->bind(renderPass); }
        if (volumetricCloudNoise != nullptr) { volumetricCloudNoise->bind(renderPass, 3U); }
        if (atmosphereLookupTextures != nullptr) { atmosphereLookupTextures->bind(renderPass, 5U); }
        if (cascadeShadowRenderer != nullptr) { cascadeShadowRenderer->bindShadowMap(renderPass, 8U); }
        if (screenSpaceOcclusion != nullptr) { screenSpaceOcclusion->bind(renderPass, 9U); }
        SDL_GPUBuffer* shellBlocksBuffer = gpuArenas.meshletArena.shellBlocksStorageBuffer;
        SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &shellBlocksBuffer, 1U);
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
        issueMeshletIndexedDraws(renderPass, commandBuffer, gpuArenas.meshletArena, surfaceUniforms,
                                 drawBatches.meshletBatches, false, true);
    }

    if (opaqueFluidPipeline != nullptr && !drawBatches.opaqueFluidBatches.empty() &&
        gpuArenas.opaqueFluidArena.vertexStorageBuffer != nullptr &&
        gpuArenas.staticFluidIndexState.indexBuffer != nullptr) {
        archetypeFluid::TileFluidGpuArenaState opaqueFluidView{};
        opaqueFluidView.vertexStorageBuffer = gpuArenas.opaqueFluidArena.vertexStorageBuffer;
        archetypeFluid::detail::recordOpaqueFluidDrawPass(
            renderPass, commandBuffer, opaqueFluidPipeline, opaqueFluidView,
            gpuArenas.staticFluidIndexState.indexBuffer, drawBatches.opaqueFluidBatches, fallbacks, surfaceUniforms,
            atmosphereLookupUniforms, magmaCrustUniforms, cascadeShadowUniforms, surfaceClipmap, volumetricCloudNoise,
            atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion);
    }
}

} // namespace derivean::render::terrainTileManager::detail
