// Cohesion note (~396 lines): owns unified terrain-tile depth, opaque, and fast-froxel PSO dispatch over shared
// CDLOD, volumetric, and opaque-fluid GPU arenas so pipeline binding and uniform pushing stay in one place.
#pragma once

#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/schema/ArchetypeFluidPassUniforms.hpp"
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
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBatchUniforms.hpp"
#include "terrain-tile-manager/fn/AcquireCdlodTerrainPipelines.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainBatchUniforms.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::terrainTileManager::detail {

inline void bindUnifiedTerrainFragmentSamplers(
    SDL_GPURenderPass* renderPass, const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion) noexcept {
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    }
    // Terrain fragment shaders bind cascadeShadowDepthArray at slot 8 and screenSpaceAmbientOcclusionTexture at 9.
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 8U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 9U);
    }
}

inline void pushUnifiedTerrainFragmentUniforms(SDL_GPUCommandBuffer* commandBuffer,
                                               const world::PlanetSurfaceUniforms& surfaceUniforms,
                                               const world::AtmosphereLookupSamplingUniforms& resolvedLookup,
                                               const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                                               const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                               bool fastFroxelOnlyPipeline) noexcept {
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    if (fastFroxelOnlyPipeline) {
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    } else {
        SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));
    }
}

[[nodiscard]] inline bool curvedBoxFitsInsideDistanceSquared(const glm::vec3& minimumCurvedMeters,
                                                             const glm::vec3& maximumCurvedMeters,
                                                             const glm::vec3& eyeMeters,
                                                             float maximumDistanceSquared) noexcept {
    const glm::vec3 farthestDelta =
        glm::max(glm::abs(minimumCurvedMeters - eyeMeters), glm::abs(maximumCurvedMeters - eyeMeters));
    return glm::dot(farthestDelta, farthestDelta) <= maximumDistanceSquared;
}

inline void issueCdlodIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                   const TerrainTileGpuArenaState::CdlodSolidArena& cdlodArena,
                                   SDL_GPUBuffer* staticIndexBuffer, const world::PlanetSurfaceUniforms& passUniforms,
                                   const TerrainTileDrawBatches& drawBatches,
                                   std::span<const TerrainTileDrawBatches::CdlodDrawBatch> batches,
                                   bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (batches.empty() || cdlodArena.vertexStorageBuffer == nullptr || staticIndexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount = world::extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane,
                                                               frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_GPUBuffer* vertexStorageBuffer = cdlodArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{staticIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : batches) {
        if (filterAgainstPassFrustum && batch.hasCurvedBounds &&
            !world::isVolumetricCurvedBoxVisibleInFrustum(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, frustumPlanes, planeCount)) {
            continue;
        }
        const CdlodTerrainBatchUniforms batchUniforms{
            .baseVertexOffset = batch.firstVertex,
            .morphStartDistanceMeters = batch.morphStartDistanceMeters,
            .morphEndDistanceMeters = batch.morphEndDistanceMeters,
            .observerAltitudeMeters = drawBatches.observerAltitudeMeters,
            .observerChartEastMeters = drawBatches.observerChartMeters.x,
            .observerChartSouthMeters = drawBatches.observerChartMeters.y,
        };
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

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

inline void issueOpaqueFluidDepthDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                       SDL_GPUGraphicsPipeline* opaqueFluidDepthPipeline,
                                       const TerrainTileGpuArenaState& gpuArenas,
                                       const world::PlanetSurfaceUniforms& passUniforms,
                                       std::span<const archetypeFluid::TileFluidDrawBatch> batches) noexcept {
    if (opaqueFluidDepthPipeline == nullptr || batches.empty() ||
        gpuArenas.opaqueFluidArena.vertexStorageBuffer == nullptr ||
        gpuArenas.staticFluidIndexState.indexBuffer == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, opaqueFluidDepthPipeline);
    SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.opaqueFluidArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{gpuArenas.staticFluidIndexState.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    for (const archetypeFluid::TileFluidDrawBatch& batch : batches) {
        const archetypeFluid::ArchetypeFluidBatchUniforms batchUniforms{batch.firstVertex, 0U, 0U, 0U};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void recordTerrainTileDepthDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        SDL_GPUGraphicsPipeline* cdlodDepthPipeline,
                                        SDL_GPUGraphicsPipeline* volumetricDepthPipeline,
                                        const TerrainTileGpuArenaState& gpuArenas,
                                        const TerrainTileDrawBatches& drawBatches,
                                        const world::PlanetSurfaceUniforms& passUniforms,
                                        world::SurfaceDepthPassMode depthPassMode) noexcept {
    const bool isShadowCascade = depthPassMode == world::SurfaceDepthPassMode::ShadowCascade;
    if (cdlodDepthPipeline != nullptr && gpuArenas.staticCdlodIndexState.indexBuffer != nullptr) {
        const auto cdlodSlots =
            isShadowCascade ? std::span<const TerrainTileDrawBatches::CdlodDrawBatch>{drawBatches.shadowCdlodBatches}
                            : std::span<const TerrainTileDrawBatches::CdlodDrawBatch>{drawBatches.cameraCdlodBatches};
        if (!cdlodSlots.empty()) {
            SDL_BindGPUGraphicsPipeline(renderPass, cdlodDepthPipeline);
            issueCdlodIndexedDraws(renderPass, commandBuffer, gpuArenas.cdlodArena,
                                   gpuArenas.staticCdlodIndexState.indexBuffer, passUniforms, drawBatches, cdlodSlots,
                                   isShadowCascade, false);
        }
    }
    if (volumetricDepthPipeline != nullptr) {
        const auto volumetricSlots =
            isShadowCascade
                ? std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.shadowVolumetricBatches}
                : std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.cameraVolumetricBatches};
        if (!volumetricSlots.empty()) {
            SDL_BindGPUGraphicsPipeline(renderPass, volumetricDepthPipeline);
            issueVolumetricIndexedDraws(renderPass, commandBuffer, gpuArenas.volumetricArena, passUniforms,
                                        volumetricSlots, isShadowCascade, false);
        }
    }
    // Include consolidated sea-ice and molten opaque FluidChannel batches in both reversed-Z depth prepass (so GTAO
    // and Early-Z operate on the sea-ice surface rather than the submerged seabed) and directional shadow cascades.
    if (!drawBatches.opaqueFluidBatches.empty()) {
        SDL_GPUGraphicsPipeline* opaqueFluidDepthPipeline = lookupOpaqueFluidDepthPipeline(cdlodDepthPipeline);
        issueOpaqueFluidDepthDraws(renderPass, commandBuffer, opaqueFluidDepthPipeline, gpuArenas, passUniforms,
                                   drawBatches.opaqueFluidBatches);
    }
}

inline void recordTerrainTileOpaqueDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                         SDL_GPUGraphicsPipeline* cdlodOpaquePipeline,
                                         SDL_GPUGraphicsPipeline* volumetricOpaquePipeline,
                                         SDL_GPUGraphicsPipeline* opaqueFluidPipeline,
                                         const TerrainTileGpuArenaState& gpuArenas,
                                         const TerrainTileDrawBatches& drawBatches,
                                         const archetypeFluid::detail::FluidFallbackSamplersAndTextures& fallbacks,
                                         const world::PlanetSurfaceUniforms& surfaceUniforms,
                                         const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                         const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                                         const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                         const world::SurfaceLightingClipmap* surfaceClipmap,
                                         const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                         const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                                         const world::CascadeShadowRenderer* cascadeShadowRenderer,
                                         const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion) noexcept {
    const world::AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : world::AtmosphereLookupSamplingUniforms{};

    const bool useLinearHdr = surfaceUniforms.linearHdrOutput > 0.5f;
    const bool reusePrepassDepth =
        (cdlodOpaquePipeline != nullptr) && (cdlodOpaquePipeline == fallbacks.cdlodHdrDepthEqualPipeline ||
                                             cdlodOpaquePipeline == fallbacks.cdlodSdrDepthEqualPipeline);
    const bool airlessWorld = surfaceUniforms.solarIrradianceAndLightingOptions.z <= 0.0f;
    const bool froxelLookupActive =
        resolvedLookup.aerialRangeAndLookupFlags.z > 0.5f && resolvedLookup.aerialRangeAndLookupFlags.w > 0.5f;
    const bool fastFroxelEligible = magmaCrustUniforms.stateParameters.x <= 0.5f &&
                                    surfaceUniforms.regionalGeometry.y == 0U && (airlessWorld || froxelLookupActive);

    SDL_GPUGraphicsPipeline* cdlodFastFroxelPipeline =
        reusePrepassDepth ? (useLinearHdr ? fallbacks.cdlodHdrDepthEqualFastFroxelPipeline
                                          : fallbacks.cdlodSdrDepthEqualFastFroxelPipeline)
                          : (useLinearHdr ? fallbacks.cdlodHdrDepthWriteFastFroxelPipeline
                                          : fallbacks.cdlodSdrDepthWriteFastFroxelPipeline);
    SDL_GPUGraphicsPipeline* volumetricFastFroxelPipeline =
        reusePrepassDepth ? (useLinearHdr ? fallbacks.volumetricHdrDepthEqualFastFroxelPipeline
                                          : fallbacks.volumetricSdrDepthEqualFastFroxelPipeline)
                          : (useLinearHdr ? fallbacks.volumetricHdrDepthWriteFastFroxelPipeline
                                          : fallbacks.volumetricSdrDepthWriteFastFroxelPipeline);

    const bool canUseCdlodFastFroxel = fastFroxelEligible && cdlodFastFroxelPipeline != nullptr;
    const bool canUseVolumetricFastFroxel = fastFroxelEligible && volumetricFastFroxelPipeline != nullptr;
    const float maximumFroxelDistanceMeters = resolvedLookup.aerialRangeAndLookupFlags.x;
    const float maximumFroxelDistanceSquared = maximumFroxelDistanceMeters * maximumFroxelDistanceMeters;
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);

    bool unifiedSamplersBound = false;
    bool fastUniformsActive = false;
    bool fullUniformsActive = false;
    const auto ensureUnifiedBindings = [&](bool fastFroxelOnly) noexcept {
        if (!unifiedSamplersBound) {
            bindUnifiedTerrainFragmentSamplers(renderPass, surfaceClipmap, volumetricCloudNoise,
                                               atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion);
            unifiedSamplersBound = true;
        }
        if (fastFroxelOnly && !fastUniformsActive) {
            pushUnifiedTerrainFragmentUniforms(commandBuffer, surfaceUniforms, resolvedLookup, magmaCrustUniforms,
                                               cascadeShadowUniforms, true);
            fastUniformsActive = true;
            fullUniformsActive = false;
        } else if (!fastFroxelOnly && !fullUniformsActive) {
            pushUnifiedTerrainFragmentUniforms(commandBuffer, surfaceUniforms, resolvedLookup, magmaCrustUniforms,
                                               cascadeShadowUniforms, false);
            fullUniformsActive = true;
            fastUniformsActive = false;
        }
    };

    if (cdlodOpaquePipeline != nullptr && !drawBatches.cameraCdlodBatches.empty() &&
        gpuArenas.cdlodArena.vertexStorageBuffer != nullptr && gpuArenas.staticCdlodIndexState.indexBuffer != nullptr) {
        if (!canUseCdlodFastFroxel) {
            SDL_BindGPUGraphicsPipeline(renderPass, cdlodOpaquePipeline);
            ensureUnifiedBindings(false);
            issueCdlodIndexedDraws(renderPass, commandBuffer, gpuArenas.cdlodArena,
                                   gpuArenas.staticCdlodIndexState.indexBuffer, surfaceUniforms, drawBatches,
                                   drawBatches.cameraCdlodBatches, false, true);
        } else if (airlessWorld) {
            SDL_BindGPUGraphicsPipeline(renderPass, cdlodFastFroxelPipeline);
            ensureUnifiedBindings(true);
            issueCdlodIndexedDraws(renderPass, commandBuffer, gpuArenas.cdlodArena,
                                   gpuArenas.staticCdlodIndexState.indexBuffer, surfaceUniforms, drawBatches,
                                   drawBatches.cameraCdlodBatches, false, true);
        } else {
            const auto bindCdlodVertexInputs = [&]() noexcept {
                SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.cdlodArena.vertexStorageBuffer;
                SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
                const SDL_GPUBufferBinding indexBinding{gpuArenas.staticCdlodIndexState.indexBuffer, 0U};
                SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
            };
            const auto drawSingleCdlodBatch = [&](const TerrainTileDrawBatches::CdlodDrawBatch& batch) noexcept {
                const CdlodTerrainBatchUniforms batchUniforms{
                    .baseVertexOffset = batch.firstVertex,
                    .morphStartDistanceMeters = batch.morphStartDistanceMeters,
                    .morphEndDistanceMeters = batch.morphEndDistanceMeters,
                    .observerAltitudeMeters = drawBatches.observerAltitudeMeters,
                    .observerChartEastMeters = drawBatches.observerChartMeters.x,
                    .observerChartSouthMeters = drawBatches.observerChartMeters.y,
                };
                SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
                SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
            };
            const auto batchFitsInsideFroxel = [&](const TerrainTileDrawBatches::CdlodDrawBatch& batch) noexcept {
                return batch.hasCurvedBounds &&
                       curvedBoxFitsInsideDistanceSquared(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, maximumFroxelDistanceSquared);
            };

            bool boundFastPipeline = false;
            bool hasFarFallbackBatches = false;
            for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : drawBatches.cameraCdlodBatches) {
                if (!batchFitsInsideFroxel(batch)) {
                    hasFarFallbackBatches = true;
                    continue;
                }
                if (!boundFastPipeline) {
                    SDL_BindGPUGraphicsPipeline(renderPass, cdlodFastFroxelPipeline);
                    ensureUnifiedBindings(true);
                    bindCdlodVertexInputs();
                    boundFastPipeline = true;
                }
                drawSingleCdlodBatch(batch);
            }
            if (hasFarFallbackBatches) {
                SDL_BindGPUGraphicsPipeline(renderPass, cdlodOpaquePipeline);
                ensureUnifiedBindings(false);
                if (!boundFastPipeline) {
                    bindCdlodVertexInputs();
                }
                for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : drawBatches.cameraCdlodBatches) {
                    if (!batchFitsInsideFroxel(batch)) {
                        drawSingleCdlodBatch(batch);
                    }
                }
            }
        }
    }

    if (volumetricOpaquePipeline != nullptr && !drawBatches.cameraVolumetricBatches.empty() &&
        gpuArenas.volumetricArena.vertexStorageBuffer != nullptr && gpuArenas.volumetricArena.indexBuffer != nullptr) {
        const bool allVolumetricInsideFroxel =
            canUseVolumetricFastFroxel && (airlessWorld || [&]() noexcept {
                for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : drawBatches.cameraVolumetricBatches) {
                    if (!curvedBoxFitsInsideDistanceSquared(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                            eyeMeters, maximumFroxelDistanceSquared)) {
                        return false;
                    }
                }
                return true;
            }());
        SDL_BindGPUGraphicsPipeline(renderPass, allVolumetricInsideFroxel ? volumetricFastFroxelPipeline
                                                                          : volumetricOpaquePipeline);
        ensureUnifiedBindings(allVolumetricInsideFroxel);
        issueVolumetricIndexedDraws(renderPass, commandBuffer, gpuArenas.volumetricArena, surfaceUniforms,
                                    drawBatches.cameraVolumetricBatches, false, true);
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
