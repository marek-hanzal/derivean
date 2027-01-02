// Cohesive Pass 2 translucent GPU fluid pass recorder (288 lines): stages the opaque scene refraction copy, binds
// JONSWAP wave, unified fluid flow-patch/wavelet, atmosphere lookup, aurora hemisphere, and 2-channel Beer Volumetric
// Shadow Map resources, and records indirect meshlet translucent fluid draws.
#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "gpu-fluid/fn/GpuFluidBufferResources.hpp"
#include "gpu-fluid/schema/GpuFluidOpaqueSceneCopyState.hpp"
#include "gpu-fluid/schema/GpuFluidTranslucentPassInputs.hpp"
#include "gpu-fluid/schema/GpuTranslucentFluidPassUniforms.hpp"
#include "unified-fluid/service/UnifiedFluidPipelineRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::gpuFluid {

namespace detail {

[[nodiscard]] inline bool ensureOpaqueSceneCopyTextures(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                        std::uint32_t heightPixels, SDL_GPUTextureFormat colorFormat,
                                                        GpuFluidOpaqueSceneCopyState& stateInOut,
                                                        SDL_GPUTexture* externalColorCopyTexture = nullptr) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U || colorFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    const bool colorCopyMatches =
        externalColorCopyTexture != nullptr
            ? (!stateInOut.ownsColorCopyTexture && stateInOut.colorCopyTexture == externalColorCopyTexture)
            : (stateInOut.ownsColorCopyTexture && stateInOut.colorCopyTexture != nullptr);
    if (colorCopyMatches && stateInOut.depthCopyTexture != nullptr && stateInOut.widthPixels == widthPixels &&
        stateInOut.heightPixels == heightPixels && stateInOut.colorFormat == colorFormat) {
        return true;
    }

    constexpr SDL_GPUTextureUsageFlags copyUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    const bool depthMatches = stateInOut.depthCopyTexture != nullptr && stateInOut.widthPixels == widthPixels &&
                              stateInOut.heightPixels == heightPixels;
    if (!depthMatches) {
        stateInOut.release(device);
        stateInOut.depthCopyTexture =
            device::createTexture2d(device, widthPixels, heightPixels, gpuFluidDepthCopyFormat, copyUsage);
        if (stateInOut.depthCopyTexture == nullptr) {
            stateInOut.release(device);
            return false;
        }
        stateInOut.widthPixels = widthPixels;
        stateInOut.heightPixels = heightPixels;
    }

    if (externalColorCopyTexture != nullptr) {
        if (stateInOut.ownsColorCopyTexture) {
            device::releaseTextureIfValid(device, stateInOut.colorCopyTexture);
        }
        stateInOut.colorCopyTexture = externalColorCopyTexture;
        stateInOut.ownsColorCopyTexture = false;
    } else if (!stateInOut.ownsColorCopyTexture || stateInOut.colorCopyTexture == nullptr ||
               stateInOut.colorFormat != colorFormat) {
        if (stateInOut.ownsColorCopyTexture) {
            device::releaseTextureIfValid(device, stateInOut.colorCopyTexture);
        }
        stateInOut.colorCopyTexture =
            device::createTexture2d(device, widthPixels, heightPixels, colorFormat, copyUsage);
        stateInOut.ownsColorCopyTexture = stateInOut.colorCopyTexture != nullptr;
        if (stateInOut.colorCopyTexture == nullptr) {
            stateInOut.release(device);
            return false;
        }
    }
    stateInOut.colorFormat = colorFormat;
    return true;
}

[[nodiscard]] inline bool recordOpaqueSceneDownsample(SDL_GPUCommandBuffer* commandBuffer,
                                                      SDL_GPUGraphicsPipeline* downsamplePipeline,
                                                      SDL_GPUTexture* colorSource, SDL_GPUTexture* colorDestination,
                                                      SDL_GPUTexture* depthSource, SDL_GPUTexture* depthDestination,
                                                      SDL_GPUSampler* linearClampSampler,
                                                      SDL_GPUSampler* nearestClampSampler) noexcept {
    const std::array<SDL_GPUColorTargetInfo, 2U> targetInformations{{
        {.texture = colorDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
        {.texture = depthDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
    }};
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commandBuffer, targetInformations.data(), 2U, nullptr);
    if (pass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, downsamplePipeline);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> sourceBindings{{
        {colorSource, linearClampSampler},
        {depthSource, nearestClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(pass, 0U, sourceBindings.data(), 2U);
    device::drawGpuPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

[[nodiscard]] inline GpuTranslucentFluidPassUniforms buildTranslucentFluidPassUniforms(
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, bool hasOpaqueSceneCopies, const SDL_Rect* viewport, std::uint32_t visibleBaseOffset,
    const volumetricFog::VolumetricFogApplyUniforms* volumetricFogApplyUniforms = nullptr) noexcept {
    const bool hasCustomViewport = viewport != nullptr && viewport->w > 0 && viewport->h > 0;
    const glm::vec3 rawLookDirection{explorerView.look};
    const float lookLength = glm::length(rawLookDirection);
    const glm::vec3 lookUnit = lookLength > 1.0e-5f ? (rawLookDirection / lookLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;
    return GpuTranslucentFluidPassUniforms{
        .viewportOriginAndInverseDepthSize =
            {
                hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f,
                targetWidthPixels > 0U ? (1.0f / static_cast<float>(targetWidthPixels)) : 0.0f,
                targetHeightPixels > 0U ? (1.0f / static_cast<float>(targetHeightPixels)) : 0.0f,
            },
        .projectionNearFarAndOutputFlags =
            {
                nearPlaneMeters,
                farPlaneMeters,
                useLinearHdrPipeline ? 1.0f : 0.0f,
                hasOpaqueSceneCopies ? 1.0f : 0.0f,
            },
        .cameraLookChartAndReserved = {lookUnit, 0.0f},
        .viewportSizeAndOffsets = {visibleBaseOffset, viewportWidthPixels, viewportHeightPixels, 0U},
        .volumetricFogDepthDistribution =
            (volumetricFogApplyUniforms != nullptr && volumetricFogApplyUniforms->exposureAndOutputFlags.z > 0.5f)
                ? volumetricFogApplyUniforms->depthDistributionParameters
                : glm::vec4{0.0f, 0.0f, 0.0f, 0.0f},
    };
}

[[nodiscard]] inline bool recordGpuFluidTranslucentRenderPass(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUDevice* device, SDL_GPUTextureFormat cachedFallbackColorFormat,
    SDL_GPUSampler* linearClampSampler, SDL_GPUSampler* nearestClampSampler, const GpuFluidPipelineSet& pipelines,
    const GpuFluidBufferResources& resources, GpuFluidOpaqueSceneCopyState& opaqueSceneCopyState,
    const GpuFluidTranslucentPassInputs& passInputs) noexcept {
    const SDL_GPUTextureFormat resolvedColorFormat =
        passInputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? passInputs.colorTargetFormat
            : (passInputs.useLinearHdrPipeline ? gpuFluidHdrColorFormat : graphicsDevice.swapchainFormat());
    SDL_GPUGraphicsPipeline* pipeline =
        (passInputs.useLinearHdrPipeline && resolvedColorFormat == gpuFluidHdrColorFormat)
            ? pipelines.translucentHdrPipeline
            : ((!passInputs.useLinearHdrPipeline && resolvedColorFormat == cachedFallbackColorFormat)
                   ? pipelines.translucentSdrPipeline
                   : acquireTranslucentGpuFluidPipeline(graphicsDevice, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }

    const std::uint32_t halfWidthPixels = std::max(1U, (passInputs.depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (passInputs.depthHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == gpuFluidHdrColorFormat
            ? pipelines.downsampleHdrPipeline
            : acquireOpaqueSceneDownsamplePipeline(graphicsDevice, resolvedColorFormat);
    const bool copyOpaqueScene =
        passInputs.useLinearHdrPipeline && passInputs.depthWidthPixels > 0U && passInputs.depthHeightPixels > 0U &&
        downsamplePipeline != nullptr &&
        ensureOpaqueSceneCopyTextures(
            device, halfWidthPixels, halfHeightPixels, resolvedColorFormat, opaqueSceneCopyState,
            resolvedColorFormat == gpuFluidHdrColorFormat ? passInputs.externalOpaqueColorCopyTexture : nullptr);
    if (copyOpaqueScene &&
        !recordOpaqueSceneDownsample(passInputs.commandBuffer, downsamplePipeline, passInputs.colorTarget,
                                     opaqueSceneCopyState.colorCopyTexture, passInputs.depthTarget,
                                     opaqueSceneCopyState.depthCopyTexture, linearClampSampler, nearestClampSampler)) {
        return false;
    }

    const bool storeDepthAfterPass =
        passInputs.preserveDepthAfterPass || passInputs.surfaceUniforms->regionalGeometry.z != 0U;
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = passInputs.colorTarget, .load_op = SDL_GPU_LOADOP_LOAD, .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = passInputs.depthTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = storeDepthAfterPass ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE};
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(passInputs.commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }
    if (passInputs.viewport != nullptr && passInputs.viewport->w > 0 && passInputs.viewport->h > 0) {
        const SDL_Rect& bounds = *passInputs.viewport;
        const SDL_GPUViewport gpuViewport{static_cast<float>(bounds.x),
                                          static_cast<float>(bounds.y),
                                          static_cast<float>(bounds.w),
                                          static_cast<float>(bounds.h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &bounds);
    }

    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    passInputs.oceanWaveFieldTextures->bindVertex(renderPass, 0U);
    SDL_GPUTexture* const shallowWaterFlowPatchTexture =
        (passInputs.unifiedFluidRenderer != nullptr &&
         passInputs.unifiedFluidRenderer->activeShallowWaterFlowPatchTexture() != nullptr)
            ? passInputs.unifiedFluidRenderer->activeShallowWaterFlowPatchTexture()
            : resources.fallbackColorTexture2d;
    SDL_GPUTexture* const shorelineWaveletFieldTexture =
        (passInputs.unifiedFluidRenderer != nullptr &&
         passInputs.unifiedFluidRenderer->activeShorelineWaveletFieldTexture() != nullptr)
            ? passInputs.unifiedFluidRenderer->activeShorelineWaveletFieldTexture()
            : resources.fallbackColorTexture2d;
    const SDL_GPUTextureSamplerBinding unifiedFluidVertexWaveletSampler{shorelineWaveletFieldTexture,
                                                                        linearClampSampler};
    SDL_BindGPUVertexSamplers(renderPass, 2U, &unifiedFluidVertexWaveletSampler, 1U);
    passInputs.surfaceClipmap->bind(renderPass);
    passInputs.volumetricCloudNoise->bind(renderPass, 3U);
    passInputs.oceanWaveFieldTextures->bind(renderPass, 5U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> opaqueSceneBindings{{
        {copyOpaqueScene ? opaqueSceneCopyState.colorCopyTexture : resources.fallbackColorTexture2d,
         linearClampSampler},
        {copyOpaqueScene ? opaqueSceneCopyState.depthCopyTexture : resources.fallbackDepthTexture2d,
         nearestClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 7U, opaqueSceneBindings.data(), 2U);
    passInputs.atmosphereLookupTextures->bind(renderPass, 9U);
    const std::array<SDL_GPUTextureSamplerBinding, 4U> unifiedFluidAndSkyReflectionSamplers{{
        {passInputs.auroraHemisphereRadianceTexture != nullptr ? passInputs.auroraHemisphereRadianceTexture
                                                               : resources.fallbackColorTexture2d,
         linearClampSampler},
        {shallowWaterFlowPatchTexture, linearClampSampler},
        {shorelineWaveletFieldTexture, linearClampSampler},
        {passInputs.integratedVolumetricFogTexture != nullptr
             ? passInputs.integratedVolumetricFogTexture
             : passInputs.atmosphereLookupTextures->aerialOpticalDepthTexture(),
         linearClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 12U, unifiedFluidAndSkyReflectionSamplers.data(),
                                static_cast<std::uint32_t>(unifiedFluidAndSkyReflectionSamplers.size()));
    SDL_GPUBuffer* const beerShadowBuffer = passInputs.volumetricBeerShadowBuffer != nullptr
                                                ? passInputs.volumetricBeerShadowBuffer
                                                : resources.fallbackVolumetricBeerShadowBuffer;
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &beerShadowBuffer, 1U);

    const world::AtmosphereLookupSamplingUniforms lookupUniforms =
        passInputs.atmosphereLookupTextures->samplingUniforms();
    const unifiedFluid::UnifiedFluidSamplingUniforms unifiedFluidSamplingUniforms =
        passInputs.unifiedFluidRenderer != nullptr ? passInputs.unifiedFluidRenderer->samplingUniforms()
                                                   : unifiedFluid::UnifiedFluidSamplingUniforms{};
    const GpuTranslucentFluidPassUniforms passUniforms = buildTranslucentFluidPassUniforms(
        copyOpaqueScene ? passInputs.depthWidthPixels : 0U, copyOpaqueScene ? passInputs.depthHeightPixels : 0U,
        *passInputs.explorerView, passInputs.nearPlaneMeters, passInputs.farPlaneMeters,
        passInputs.useLinearHdrPipeline, copyOpaqueScene, passInputs.viewport,
        gpuFluidIndirectSlotTranslucentCamera * gpuFluidMeshletTotalCount, passInputs.volumetricFogApplyUniforms);
    SDL_PushGPUVertexUniformData(passInputs.commandBuffer, 0U, passInputs.surfaceUniforms,
                                 sizeof(*passInputs.surfaceUniforms));
    SDL_PushGPUVertexUniformData(passInputs.commandBuffer, 1U, &passUniforms, sizeof(passUniforms));
    SDL_PushGPUVertexUniformData(passInputs.commandBuffer, 2U, &unifiedFluidSamplingUniforms,
                                 sizeof(unifiedFluidSamplingUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 0U, passInputs.surfaceUniforms,
                                   sizeof(*passInputs.surfaceUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 1U, &passUniforms, sizeof(passUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 2U, &lookupUniforms, sizeof(lookupUniforms));
    SDL_PushGPUFragmentUniformData(passInputs.commandBuffer, 3U, &unifiedFluidSamplingUniforms,
                                   sizeof(unifiedFluidSamplingUniforms));

    const std::array<SDL_GPUBuffer*, 2U> vertexBuffers{resources.visibleFluidIndicesBuffer,
                                                       resources.fluidMeshletVerticesBuffer};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{passInputs.staticMeshletIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    device::drawGpuIndexedPrimitivesIndirect(renderPass, resources.indirectCommandsBuffer,
                                             gpuFluidIndirectSlotTranslucentCamera *
                                                 static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand)),
                                             1U);
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace detail

} // namespace derivean::render::gpuFluid
