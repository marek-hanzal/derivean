#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysPassInputs.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysResources.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysUniforms.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::epipolarGodRays::detail {

[[nodiscard]] inline bool recordEpipolarGodRaysBuildSlicesPass(
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing, const EpipolarGodRaysPassInputs& inputs,
    const EpipolarGodRaysPipelineSet& pipelines, const EpipolarGodRaysResources& resources,
    const EpipolarGodRaysUniforms& epipolarUniforms) noexcept {
    if (uploadRing == nullptr || inputs.commandBuffer == nullptr || inputs.visibilityDepthBuffer == nullptr ||
        inputs.cameraFrameUniforms == nullptr || !pipelines.isComplete() || !resources.isComplete()) {
        return false;
    }

    // 0. Reset indirect dispatch command {0, 1, 1} and worklist counters via persistent UnifiedMemoryUploadRing.
    {
        constexpr std::array<std::uint32_t, epipolarCounterWordCount> initialWords{
            0U, 0U, epipolarTotalSampleCount, 0U, 0U, 1U, 1U, 0U};
        if (!uploadRing->uploadBuffer(inputs.commandBuffer, resources.epipolarIndirectDispatchAndCountersBuffer, 0U,
                                      initialWords.data(), epipolarIndirectDispatchAndCountersBytes, true)) {
            return false;
        }
    }

    // 1. Pass 1: Build 512x256 epipolar depth/discontinuity map, O(log N) source scan, and compacted raymarch list.
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> writeTextures{{
        {resources.epipolarDepthTexture, 0U, 0U, false, 0U, 0U, 0U},
        {resources.epipolarInterpolationSourceTexture, 0U, 0U, false, 0U, 0U, 0U},
    }};
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBuffers{{
        {resources.epipolarSliceEndpointsBuffer, false, 0U, 0U, 0U},
        {resources.epipolarRaymarchWorkListBuffer, false, 0U, 0U, 0U},
        {resources.epipolarIndirectDispatchAndCountersBuffer, false, 0U, 0U, 0U},
    }};
    SDL_GPUComputePass* buildPass =
        SDL_BeginGPUComputePass(inputs.commandBuffer, writeTextures.data(), static_cast<Uint32>(writeTextures.size()),
                                writeBuffers.data(), static_cast<Uint32>(writeBuffers.size()));
    if (buildPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(buildPass, pipelines.buildSlicesPipeline);
    SDL_BindGPUComputeStorageBuffers(buildPass, 0U, &inputs.visibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                  sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, &epipolarUniforms, sizeof(epipolarUniforms));
    SDL_DispatchGPUCompute(buildPass, 1U, epipolarSliceCount, 1U);
    SDL_EndGPUComputePass(buildPass);
    return true;
}

inline void dispatchEpipolarGodRaysRaymarchIntoComputePass(SDL_GPUComputePass* raymarchPass,
                                                           const EpipolarGodRaysPassInputs& inputs,
                                                           const EpipolarGodRaysPipelineSet& pipelines,
                                                           const EpipolarGodRaysResources& resources,
                                                           const EpipolarGodRaysUniforms& epipolarUniforms,
                                                           SDL_GPUSampler* linearClampSampler,
                                                           SDL_GPUSampler* nearestClampSampler) noexcept {
    SDL_GPUTexture* resolvedShadowAtlas =
        (inputs.virtualShadowMapActive && inputs.virtualShadowPhysicalAtlasTexture != nullptr)
            ? inputs.virtualShadowPhysicalAtlasTexture
            : resources.fallbackShadowTexture2d;
    SDL_GPUTexture* resolvedClipmapHeight =
        (inputs.surfaceClipmapActive && inputs.surfaceLightingClipmapHeightTexture != nullptr)
            ? inputs.surfaceLightingClipmapHeightTexture
            : resources.fallbackClipmapTexture2dArray;
    SDL_GPUSampler* resolvedClipmapSampler =
        (inputs.surfaceClipmapActive && inputs.surfaceLightingClipmapSampler != nullptr)
            ? inputs.surfaceLightingClipmapSampler
            : linearClampSampler;
    SDL_GPUTexture* resolvedTransmittance =
        (inputs.atmosphereTransmittanceLookupActive && inputs.atmosphereDirectTransmittanceTexture != nullptr)
            ? inputs.atmosphereDirectTransmittanceTexture
            : resources.fallbackTransmittanceTexture2d;
    SDL_GPUBuffer* resolvedPageTable = (inputs.virtualShadowMapActive && inputs.virtualShadowPageTableBuffer != nullptr)
                                           ? inputs.virtualShadowPageTableBuffer
                                           : resources.fallbackPageTableBuffer;
    const virtualShadowMaps::VirtualShadowMapUniforms fallbackShadowUniforms{};
    const virtualShadowMaps::VirtualShadowMapUniforms* resolvedShadowUniforms =
        (inputs.virtualShadowMapActive && inputs.virtualShadowMapUniforms != nullptr) ? inputs.virtualShadowMapUniforms
                                                                                      : &fallbackShadowUniforms;

    const std::array<SDL_GPUTextureSamplerBinding, 4U> raymarchSamplers{{
        {resources.epipolarDepthTexture, nearestClampSampler},
        {resolvedShadowAtlas, nearestClampSampler},
        {resolvedClipmapHeight, resolvedClipmapSampler},
        {resolvedTransmittance, linearClampSampler},
    }};
    SDL_GPUBuffer* resolvedBeerShadow = inputs.volumetricBeerShadowBuffer != nullptr
                                            ? inputs.volumetricBeerShadowBuffer
                                            : resources.fallbackVolumetricBeerShadowBuffer;
    const std::array<SDL_GPUBuffer*, 5U> raymarchReadBuffers{
        resources.epipolarSliceEndpointsBuffer,
        resources.epipolarRaymarchWorkListBuffer,
        resources.epipolarIndirectDispatchAndCountersBuffer,
        resolvedPageTable,
        resolvedBeerShadow,
    };
    SDL_BindGPUComputePipeline(raymarchPass, pipelines.raymarchScatteringPipeline);
    SDL_BindGPUComputeSamplers(raymarchPass, 0U, raymarchSamplers.data(), static_cast<Uint32>(raymarchSamplers.size()));
    SDL_BindGPUComputeStorageBuffers(raymarchPass, 0U, raymarchReadBuffers.data(),
                                     static_cast<Uint32>(raymarchReadBuffers.size()));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                  sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
                                  sizeof(world::PlanetSurfaceUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, resolvedShadowUniforms,
                                  sizeof(virtualShadowMaps::VirtualShadowMapUniforms));
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 3U, &epipolarUniforms, sizeof(epipolarUniforms));
    device::dispatchGpuComputeIndirect(raymarchPass, resources.epipolarIndirectDispatchAndCountersBuffer,
                                       epipolarIndirectDispatchByteOffset);
}

[[nodiscard]] inline bool recordEpipolarGodRaysInterpolatePass(const EpipolarGodRaysPassInputs& inputs,
                                                               const EpipolarGodRaysPipelineSet& pipelines,
                                                               const EpipolarGodRaysResources& resources,
                                                               const EpipolarGodRaysUniforms& epipolarUniforms,
                                                               SDL_GPUSampler* nearestClampSampler) noexcept {
    // 3. Pass 3: Depth-aware 1D epipolar interpolation across all 512 x 256 samples.
    const SDL_GPUStorageTextureReadWriteBinding interpolatedWriteBinding{
        resources.epipolarInterpolatedScatteringTexture, 0U, 0U, false, 0U, 0U, 0U};
    SDL_GPUComputePass* interpolatePass =
        SDL_BeginGPUComputePass(inputs.commandBuffer, &interpolatedWriteBinding, 1U, nullptr, 0U);
    if (interpolatePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> interpolateSamplers{{
        {resources.epipolarInitialScatteringTexture, nearestClampSampler},
        {resources.epipolarDepthTexture, nearestClampSampler},
    }};
    SDL_BindGPUComputePipeline(interpolatePass, pipelines.interpolateScatteringPipeline);
    SDL_BindGPUComputeSamplers(interpolatePass, 0U, interpolateSamplers.data(),
                               static_cast<Uint32>(interpolateSamplers.size()));
    SDL_BindGPUComputeStorageTextures(interpolatePass, 0U, &resources.epipolarInterpolationSourceTexture, 1U);
    SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &epipolarUniforms, sizeof(epipolarUniforms));
    const std::uint32_t sampleGroupCount =
        (epipolarSampleCount + epipolarInterpolateThreadGroupSize - 1U) / epipolarInterpolateThreadGroupSize;
    SDL_DispatchGPUCompute(interpolatePass, sampleGroupCount, epipolarSliceCount, 1U);
    SDL_EndGPUComputePass(interpolatePass);
    return true;
}

[[nodiscard]] inline bool recordEpipolarGodRaysCompositeRenderPass(const EpipolarGodRaysPassInputs& inputs,
                                                                   SDL_GPUGraphicsPipeline* activeCompositePipeline,
                                                                   const EpipolarGodRaysResources& resources,
                                                                   const EpipolarGodRaysUniforms& epipolarUniforms,
                                                                   SDL_GPUSampler* nearestClampSampler) noexcept {
    if (inputs.commandBuffer == nullptr || inputs.activeSceneColorTarget == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.cameraFrameUniforms == nullptr ||
        inputs.surfaceUniforms == nullptr || nearestClampSampler == nullptr || activeCompositePipeline == nullptr ||
        !resources.isComplete()) {
        return false;
    }
    // 4. Pass 4: Fullscreen depth-aware bilateral epipolar-to-screen additive composite into activeSceneColorTarget.
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = inputs.activeSceneColorTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* compositePass =
        SDL_BeginGPURenderPass(inputs.commandBuffer, &colorTargetInformation, 1U, nullptr);
    if (compositePass == nullptr) {
        return false;
    }
    if (inputs.activeSceneViewport && inputs.activeSceneViewport->w > 0 && inputs.activeSceneViewport->h > 0) {
        const SDL_Rect& viewportRectangle = *inputs.activeSceneViewport;
        const SDL_GPUViewport gpuViewport{
            static_cast<float>(viewportRectangle.x),
            static_cast<float>(viewportRectangle.y),
            static_cast<float>(viewportRectangle.w),
            static_cast<float>(viewportRectangle.h),
            0.0f,
            1.0f,
        };
        SDL_SetGPUViewport(compositePass, &gpuViewport);
        SDL_SetGPUScissor(compositePass, &viewportRectangle);
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> compositeSamplers{{
        {resources.epipolarInterpolatedScatteringTexture, nearestClampSampler},
        {resources.epipolarDepthTexture, nearestClampSampler},
    }};
    SDL_BindGPUGraphicsPipeline(compositePass, activeCompositePipeline);
    SDL_BindGPUFragmentSamplers(compositePass, 0U, compositeSamplers.data(),
                                static_cast<Uint32>(compositeSamplers.size()));
    SDL_BindGPUFragmentStorageBuffers(compositePass, 0U, &inputs.visibilityDepthBuffer, 1U);
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                   sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
                                   sizeof(world::PlanetSurfaceUniforms));
    SDL_PushGPUFragmentUniformData(inputs.commandBuffer, 2U, &epipolarUniforms, sizeof(epipolarUniforms));
    device::drawGpuPrimitives(compositePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(compositePass);
    return true;
}

[[nodiscard]] inline bool recordEpipolarGodRaysGpuPasses(
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing, const EpipolarGodRaysPassInputs& inputs,
    const EpipolarGodRaysPipelineSet& pipelines, SDL_GPUGraphicsPipeline* activeCompositePipeline,
    const EpipolarGodRaysResources& resources, const EpipolarGodRaysUniforms& epipolarUniforms,
    SDL_GPUSampler* linearClampSampler, SDL_GPUSampler* nearestClampSampler) noexcept {
    if (uploadRing == nullptr || inputs.commandBuffer == nullptr || inputs.activeSceneColorTarget == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.cameraFrameUniforms == nullptr ||
        inputs.surfaceUniforms == nullptr || linearClampSampler == nullptr || nearestClampSampler == nullptr ||
        activeCompositePipeline == nullptr || !pipelines.isComplete() || !resources.isComplete()) {
        return false;
    }
    if (!recordEpipolarGodRaysBuildSlicesPass(uploadRing, inputs, pipelines, resources, epipolarUniforms)) {
        return false;
    }
    const SDL_GPUStorageTextureReadWriteBinding scatteringWriteBinding{
        resources.epipolarInitialScatteringTexture, 0U, 0U, false, 0U, 0U, 0U};
    SDL_GPUComputePass* raymarchPass =
        SDL_BeginGPUComputePass(inputs.commandBuffer, &scatteringWriteBinding, 1U, nullptr, 0U);
    if (raymarchPass == nullptr) {
        return false;
    }
    dispatchEpipolarGodRaysRaymarchIntoComputePass(raymarchPass, inputs, pipelines, resources, epipolarUniforms,
                                                   linearClampSampler, nearestClampSampler);
    SDL_EndGPUComputePass(raymarchPass);
    if (!recordEpipolarGodRaysInterpolatePass(inputs, pipelines, resources, epipolarUniforms, nearestClampSampler)) {
        return false;
    }
    return recordEpipolarGodRaysCompositeRenderPass(inputs, activeCompositePipeline, resources, epipolarUniforms,
                                                    nearestClampSampler);
}

} // namespace derivean::render::epipolarGodRays::detail
