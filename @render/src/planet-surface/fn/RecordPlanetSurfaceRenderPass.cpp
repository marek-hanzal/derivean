#include "planet-surface/fn/RecordPlanetSurfaceRenderPass.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/service/HdrBloomPostProcess.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/DynamicSurfaceVoxelRenderer.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/PlanetSurfaceSkyRenderer.hpp"
#include "planet-surface/service/PlanetWaterSurfaceRenderer.hpp"
#include "planet-surface/service/RockFormationRenderer.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::world {
namespace {

[[nodiscard]] bool resolveDepthTargetExtent(const device::GraphicsDevice* graphicsDevice,
                                            const PlanetSurfaceDrawOptions& options, std::uint32_t& depthWidthPixelsOut,
                                            std::uint32_t& depthHeightPixelsOut) noexcept {
    depthWidthPixelsOut = options.depthTargetWidthPixels > 0U
                              ? options.depthTargetWidthPixels
                              : (graphicsDevice != nullptr ? graphicsDevice->depthWidthPixels() : 0U);
    depthHeightPixelsOut = options.depthTargetHeightPixels > 0U
                               ? options.depthTargetHeightPixels
                               : (graphicsDevice != nullptr ? graphicsDevice->depthHeightPixels() : 0U);
    return graphicsDevice != nullptr && depthWidthPixelsOut > 0U && depthHeightPixelsOut > 0U;
}

} // namespace

bool uploadPlanetSurfaceFrameResources(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, bool staticUploadRequired, bool dynamicUploadRequired,
    SurfaceGeometryGpuBuffer& staticGeometryBuffer, SurfaceGeometryGpuBuffer& dynamicGeometryBuffer,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedStaticEntries,
    std::span<const CachedSurfaceChunkGeometry* const> resolvedDynamicEntries,
    RockFormationRenderer& rockFormationRenderer, DynamicSurfaceVoxelRenderer& dynamicVoxelRenderer,
    VolumetricPlumeRenderer& volumetricPlumeRenderer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters, float aspectRatio,
    const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
    const PlanetSurfaceDrawOptions& options, std::size_t& uploadedGeometryBytesOut) {
    uploadedGeometryBytesOut = 0U;
    const auto rollbackUploadedGeometry = [&]() noexcept {
        if (staticUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(staticGeometryBuffer, false);
        }
        if (dynamicUploadRequired) {
            finishSurfaceGeometryGpuBufferSubmission(dynamicGeometryBuffer, false);
        }
        rockFormationRenderer.finishSubmission(false);
        dynamicVoxelRenderer.finishSubmission(false);
    };
    if (staticUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device, commandBuffer, staticGeometryBuffer, resolvedStaticEntries,
                                                  uploadedBytes)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (dynamicUploadRequired) {
        std::size_t uploadedBytes = 0U;
        if (!uploadCachedSurfaceChunksToGpuBuffer(device, commandBuffer, dynamicGeometryBuffer, resolvedDynamicEntries,
                                                  uploadedBytes)) {
            rollbackUploadedGeometry();
            return false;
        }
        uploadedGeometryBytesOut += uploadedBytes;
    }
    if (!rockFormationRenderer.prepareAndUpload(commandBuffer, explorer, view, radiusMeters, aspectRatio, relief,
                                                workQueue, options.allowProgressiveChunkStreaming,
                                                uploadedGeometryBytesOut) ||
        !dynamicVoxelRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters, options.dynamicVoxels) ||
        !volumetricPlumeRenderer.uploadInstances(commandBuffer, explorer, view, radiusMeters,
                                                 options.volumetricPlumes)) {
        rollbackUploadedGeometry();
        return false;
    }
    return true;
}

bool recordPlanetSurfaceRenderPasses(const PlanetSurfacePassInputs& inputs) noexcept {
    const PlanetSurfaceDrawOptions& options = *inputs.drawOptions;
    const PlanetSurfacePreparedFrame& preparedFrame = *inputs.preparedFrame;
    std::uint32_t resolvedDepthWidthPixels = 0U, resolvedDepthHeightPixels = 0U;
    const bool hdrTargetEligible =
        resolveDepthTargetExtent(inputs.graphicsDevice, options, resolvedDepthWidthPixels, resolvedDepthHeightPixels);
    SDL_GPUTexture* hdrSceneTarget =
        hdrTargetEligible
            ? inputs.hdrBloomPostProcess->prepareSceneTarget(resolvedDepthWidthPixels, resolvedDepthHeightPixels)
            : nullptr;
    const bool useLinearHdrPipeline = hdrSceneTarget != nullptr;
    PlanetSurfaceUniforms surfaceUniforms = preparedFrame.surfaceUniforms;
    PlanetSurfaceSkyUniforms skyUniforms = preparedFrame.skyUniforms;
    if (useLinearHdrPipeline) {
        surfaceUniforms.linearHdrOutput = 1.0f;
        skyUniforms.atmosphericShellParameters.w = 1.0f;
    }
    const bool hasCustomViewport = options.viewport && options.viewport->w > 0 && options.viewport->h > 0;
    const bool hasResolvedDepthExtent = resolvedDepthWidthPixels > 0U && resolvedDepthHeightPixels > 0U;
    const std::uint32_t skyViewportWidthPixels = hasCustomViewport
                                                     ? static_cast<std::uint32_t>(options.viewport->w)
                                                     : (hasResolvedDepthExtent ? resolvedDepthWidthPixels : 0U);
    const std::uint32_t skyViewportHeightPixels = hasCustomViewport
                                                      ? static_cast<std::uint32_t>(options.viewport->h)
                                                      : (hasResolvedDepthExtent ? resolvedDepthHeightPixels : 0U);
    const bool hasTerrainGeometry = inputs.staticGeometryBuffer->drawCounts.totalWordCount != 0U ||
                                    inputs.dynamicGeometryBuffer->drawCounts.totalWordCount != 0U;
    const bool hasRockFormations =
        inputs.rockFormationRenderer != nullptr && inputs.rockFormationRenderer->visibleTileCount() != 0U;
    const bool hasSurfaceGeometry = hasTerrainGeometry || hasRockFormations;
    if (inputs.skyRenderer != nullptr && skyUniforms.atmosphericShellParameters.x > 0.0f &&
        !inputs.skyRenderer->prepareAtmosphereLayer(inputs.commandBuffer, skyUniforms, *inputs.volumetricCloudNoise,
                                                    skyViewportWidthPixels, skyViewportHeightPixels,
                                                    hasSurfaceGeometry)) {
        return false;
    }
    if (inputs.atmosphereLookupTextures != nullptr &&
        !inputs.atmosphereLookupTextures->prepareFrame(
            inputs.commandBuffer, preparedFrame, *inputs.volumetricCloudNoise, resolvedDepthWidthPixels,
            resolvedDepthHeightPixels, options.viewport, hasSurfaceGeometry)) {
        return false;
    }

    const bool hasTranslucentWater = options.waterRenderingVisible && inputs.waterSurfaceRenderer != nullptr &&
                                     (inputs.staticGeometryBuffer->drawCounts.waterSurfaceChunkCount != 0U ||
                                      inputs.dynamicGeometryBuffer->drawCounts.waterSurfaceChunkCount != 0U);
    const bool hasVolumetricPlumes = inputs.volumetricPlumeRenderer->uploadedInstanceCount() != 0U;
    SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
        .clear_color =
            useLinearHdrPipeline ? SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f} : SDL_FColor{0.010f, 0.012f, 0.018f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = inputs.depthTarget,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = (hasTranslucentWater || hasVolumetricPlumes) ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }
    if (options.viewport && options.viewport->w > 0 && options.viewport->h > 0) {
        const SDL_Rect& viewportRectangle = *options.viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewportRectangle.x),
                                          static_cast<float>(viewportRectangle.y),
                                          static_cast<float>(viewportRectangle.w),
                                          static_cast<float>(viewportRectangle.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &viewportRectangle);
    }

    if (hasSurfaceGeometry) {
        inputs.surfaceClipmap->bind(renderPass);
        inputs.volumetricCloudNoise->bind(renderPass, 3U);
        inputs.oceanWaveFieldTextures->bind(renderPass, 5U);
        if (inputs.atmosphereLookupTextures != nullptr) {
            inputs.atmosphereLookupTextures->bind(renderPass, 7U);
            const AtmosphereLookupSamplingUniforms lookupUniforms = inputs.atmosphereLookupTextures->samplingUniforms();
            SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 1U, &lookupUniforms, sizeof(lookupUniforms));
        }
        if (inputs.surfaceDetailTextures != nullptr) {
            inputs.surfaceDetailTextures->bind(renderPass, 10U);
        }
        if (hasTerrainGeometry) {
            SDL_BindGPUGraphicsPipeline(renderPass,
                                        useLinearHdrPipeline ? inputs.surfacePipeline : inputs.sdrSurfacePipeline);
            const SDL_GPUBufferBinding indexBinding{inputs.indexBuffer, 0U};
            SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
            drawSurfaceGeometryGpuBuffer(renderPass, inputs.commandBuffer,
                                         withAmbientMoltenSkinUniforms(surfaceUniforms, inputs.relief),
                                         *inputs.staticGeometryBuffer);
            drawSurfaceGeometryGpuBuffer(renderPass, inputs.commandBuffer, surfaceUniforms,
                                         *inputs.dynamicGeometryBuffer);
        }
        if (hasRockFormations) {
            inputs.rockFormationRenderer->draw(renderPass, inputs.commandBuffer, surfaceUniforms, useLinearHdrPipeline);
        }
    }
    if (inputs.dynamicVoxelRenderer->uploadedInstanceCount() != 0U) {
        inputs.dynamicVoxelRenderer->draw(renderPass, inputs.commandBuffer, surfaceUniforms, useLinearHdrPipeline);
    }
    if (inputs.skyRenderer != nullptr) {
        inputs.skyRenderer->drawComposite(renderPass, inputs.commandBuffer, skyUniforms, *inputs.skyTextures,
                                          useLinearHdrPipeline);
    }
    SDL_EndGPURenderPass(renderPass);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    if (hasTranslucentWater) {
        const auto& staticCounts = inputs.staticGeometryBuffer->drawCounts;
        const auto& dynamicCounts = inputs.dynamicGeometryBuffer->drawCounts;
        const std::array<WaterSurfaceDrawBatch, 2U> waterBatches{{
            {inputs.staticGeometryBuffer->storageBuffer, staticCounts.interiorWaterSurfaceChunkCount,
             staticCounts.interiorWaterSurfaceOffsetWords, staticCounts.shorelineWaterSurfaceChunkCount,
             staticCounts.shorelineWaterSurfaceOffsetWords,
             withAmbientMoltenSkinUniforms(surfaceUniforms, inputs.relief)},
            {inputs.dynamicGeometryBuffer->storageBuffer, dynamicCounts.interiorWaterSurfaceChunkCount,
             dynamicCounts.interiorWaterSurfaceOffsetWords, dynamicCounts.shorelineWaterSurfaceChunkCount,
             dynamicCounts.shorelineWaterSurfaceOffsetWords, surfaceUniforms},
        }};
        if (!inputs.waterSurfaceRenderer->drawPass(
                inputs.commandBuffer, useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget,
                useLinearHdrPipeline ? hdrSceneTextureFormat : inputs.swapchainFormat, inputs.depthTarget,
                resolvedDepthWidthPixels, resolvedDepthHeightPixels, *inputs.surfaceClipmap,
                *inputs.volumetricCloudNoise, *inputs.oceanWaveFieldTextures, *inputs.atmosphereLookupTextures,
                preparedFrame.explorerView, 0.06f, farPlaneMeters, useLinearHdrPipeline, options.viewport,
                waterBatches)) {
            return false;
        }
    }

    if (hasVolumetricPlumes &&
        !inputs.volumetricPlumeRenderer->drawPass(
            inputs.commandBuffer, useLinearHdrPipeline ? hdrSceneTarget : inputs.colorTarget, inputs.depthTarget,
            resolvedDepthWidthPixels, resolvedDepthHeightPixels, surfaceUniforms, preparedFrame.explorerView, 0.06f,
            farPlaneMeters, useLinearHdrPipeline, options.viewport)) {
        return false;
    }

    if (useLinearHdrPipeline &&
        !inputs.hdrBloomPostProcess->applyBloomAndResolve(inputs.commandBuffer, inputs.colorTarget,
                                                          inputs.swapchainFormat, options.viewport)) {
        return false;
    }
    return true;
}

} // namespace derivean::render::world
