#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/fn/AcquireTemporalSuperResolutionPipelines.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionFramePlan.hpp"
#include "temporal-super-resolution/schema/TemporalSuperResolutionUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::temporalSuperResolution::detail {

[[nodiscard]] constexpr std::uint32_t computeTemporalDispatchGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + temporalSuperResolutionComputeThreadGroupSize - 1U) /
           temporalSuperResolutionComputeThreadGroupSize;
}

// Sequences Motion Vector + Disocclusion compute, Native-Res TSR Resolve compute, and HDR-safe RCAS presentation.
[[nodiscard]] inline bool recordTemporalSuperResolutionPasses(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUCommandBuffer* commandBuffer,
    const TemporalSuperResolutionPipelineSet& pipelines, SDL_GPUSampler* linearClampSampler,
    SDL_GPUSampler* nearestClampSampler, const TemporalSuperResolutionFramePlan& framePlan,
    SDL_GPUTexture* currentHardwareDepthTexture, SDL_GPUTexture* previousMotionAndDepthTexture,
    SDL_GPUTexture* currentMotionAndDepthOutputTexture, SDL_GPUTexture* previousHistoryColorTexture,
    SDL_GPUTexture* currentHistoryColorOutputTexture, SDL_GPUTexture* destinationHdrSceneTexture,
    SDL_GPUTextureFormat destinationHdrSceneFormat) noexcept {
    const auto internalWidth = static_cast<std::uint32_t>(framePlan.internalViewport.w);
    const auto internalHeight = static_cast<std::uint32_t>(framePlan.internalViewport.h);
    const auto displayWidth = static_cast<std::uint32_t>(framePlan.displayViewport.w);
    const auto displayHeight = static_cast<std::uint32_t>(framePlan.displayViewport.h);
    const float inverseBackingWidth = 1.0f / static_cast<float>(framePlan.backingWidthPixels);
    const float inverseBackingHeight = 1.0f / static_cast<float>(framePlan.backingHeightPixels);

    // 1. Compute internal-resolution camera reprojection velocity and temporal depth disocclusion confidence.
    {
        const SDL_GPUStorageTextureReadWriteBinding motionOutputBinding{
            currentMotionAndDepthOutputTexture, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* motionPass = SDL_BeginGPUComputePass(commandBuffer, &motionOutputBinding, 1U, nullptr, 0U);
        if (motionPass == nullptr) {
            return false;
        }
        const TemporalMotionVectorUniforms motionUniforms{
            .previousUnjitteredViewProjection = framePlan.previousUnjitteredViewProjection,
            .cameraDisplacementProjectedMetersAndHistoryFlag = {framePlan.cameraDisplacementProjectedMeters,
                                                                framePlan.historyValid ? 1.0f : 0.0f},
            .unjitteredViewLookAndNearPlaneMeters = {framePlan.unjitteredViewLookUnit, framePlan.nearPlaneMeters},
            .viewRightScaledAndFarPlaneMeters = {framePlan.viewRightScaled, framePlan.farPlaneMeters},
            .viewUpScaledAndReserved = {framePlan.viewUpScaled, 0.0f},
            .previousCameraLookUnitAndReserved = {framePlan.previousCameraLookUnit, 0.0f},
            .jitterNormalizedDeviceAndViewportCoordinates = {framePlan.jitterNormalizedDeviceCoordinates,
                                                             framePlan.jitterViewportCoordinates},
            .inverseInternalAndBackingSizes = {1.0f / static_cast<float>(internalWidth),
                                               1.0f / static_cast<float>(internalHeight), inverseBackingWidth,
                                               inverseBackingHeight},
            .previousInternalOriginAndExtentCoordinates =
                {0.0f, 0.0f, static_cast<float>(framePlan.previousInternalWidthPixels) * inverseBackingWidth,
                 static_cast<float>(framePlan.previousInternalHeightPixels) * inverseBackingHeight},
            .internalViewportOriginAndExtent = {static_cast<std::uint32_t>(framePlan.internalViewport.x),
                                                static_cast<std::uint32_t>(framePlan.internalViewport.y), internalWidth,
                                                internalHeight},
            .backingDimensionsAndPreviousInternalExtent = {framePlan.backingWidthPixels, framePlan.backingHeightPixels,
                                                           framePlan.previousInternalWidthPixels,
                                                           framePlan.previousInternalHeightPixels},
        };
        const std::array<SDL_GPUTextureSamplerBinding, 2U> motionSamplers{{
            {currentHardwareDepthTexture, nearestClampSampler},
            {previousMotionAndDepthTexture, nearestClampSampler},
        }};
        SDL_BindGPUComputePipeline(motionPass, pipelines.motionVectorsPipeline);
        SDL_BindGPUComputeSamplers(motionPass, 0U, motionSamplers.data(), 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &motionUniforms, sizeof(motionUniforms));
        SDL_DispatchGPUCompute(motionPass, computeTemporalDispatchGroupCount(internalWidth),
                               computeTemporalDispatchGroupCount(internalHeight), 1U);
        SDL_EndGPUComputePass(motionPass);
    }

    // 2. Accumulate jittered internal-resolution linear HDR samples into native-resolution RGBA16F ping-pong history.
    {
        const SDL_GPUStorageTextureReadWriteBinding historyOutputBinding{
            currentHistoryColorOutputTexture, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* resolvePass =
            SDL_BeginGPUComputePass(commandBuffer, &historyOutputBinding, 1U, nullptr, 0U);
        if (resolvePass == nullptr) {
            return false;
        }
        const float minimumDisplayCenterX =
            (static_cast<float>(framePlan.displayViewport.x) + 0.5f) * inverseBackingWidth;
        const float minimumDisplayCenterY =
            (static_cast<float>(framePlan.displayViewport.y) + 0.5f) * inverseBackingHeight;
        const float maximumDisplayCenterX =
            (static_cast<float>(framePlan.displayViewport.x + framePlan.displayViewport.w) - 0.5f) *
            inverseBackingWidth;
        const float maximumDisplayCenterY =
            (static_cast<float>(framePlan.displayViewport.y + framePlan.displayViewport.h) - 0.5f) *
            inverseBackingHeight;
        const TemporalResolveUniforms resolveUniforms{
            .displayViewportOriginAndExtent = {static_cast<std::uint32_t>(framePlan.displayViewport.x),
                                               static_cast<std::uint32_t>(framePlan.displayViewport.y), displayWidth,
                                               displayHeight},
            .internalViewportOriginAndExtent = {static_cast<std::uint32_t>(framePlan.internalViewport.x),
                                                static_cast<std::uint32_t>(framePlan.internalViewport.y), internalWidth,
                                                internalHeight},
            .backingDimensionsAndFlags = {framePlan.backingWidthPixels, framePlan.backingHeightPixels,
                                          framePlan.historyValid ? 1U : 0U, framePlan.accumulatedFrameCount},
            .jitterPixelsAndRenderScale = {framePlan.jitterPixels, framePlan.activeRenderScale,
                                           framePlan.previousRenderScale},
            .inverseDisplayAndBackingSizes = {1.0f / static_cast<float>(displayWidth),
                                              1.0f / static_cast<float>(displayHeight), inverseBackingWidth,
                                              inverseBackingHeight},
            .displayBoundsCenterCoordinates = {minimumDisplayCenterX, minimumDisplayCenterY, maximumDisplayCenterX,
                                               maximumDisplayCenterY},
        };
        const std::array<SDL_GPUTextureSamplerBinding, 3U> resolveSamplers{{
            {framePlan.internalSceneColorTarget, nearestClampSampler},
            {previousHistoryColorTexture, linearClampSampler},
            {currentMotionAndDepthOutputTexture, nearestClampSampler},
        }};
        SDL_BindGPUComputePipeline(resolvePass, pipelines.resolveHistoryPipeline);
        SDL_BindGPUComputeSamplers(resolvePass, 0U, resolveSamplers.data(), 3U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &resolveUniforms, sizeof(resolveUniforms));
        SDL_DispatchGPUCompute(resolvePass, computeTemporalDispatchGroupCount(displayWidth),
                               computeTemporalDispatchGroupCount(displayHeight), 1U);
        SDL_EndGPUComputePass(resolvePass);
    }

    // 3. Apply HDR-safe AMD FidelityFX RCAS sharpening into the downstream native-resolution HDR scene target.
    SDL_GPUGraphicsPipeline* sharpeningPipeline =
        acquireTemporalSuperResolutionSharpeningPipeline(graphicsDevice, destinationHdrSceneFormat);
    if (sharpeningPipeline == nullptr) {
        return false;
    }
    const bool partialViewport = framePlan.displayViewport.x != 0 || framePlan.displayViewport.y != 0 ||
                                 displayWidth != framePlan.backingWidthPixels ||
                                 displayHeight != framePlan.backingHeightPixels;
    const SDL_GPUColorTargetInfo sharpeningTargetInformation{
        .texture = destinationHdrSceneTexture,
        .clear_color = {0.0f, 0.0f, 0.0f, 1.0f},
        .load_op = partialViewport ? SDL_GPU_LOADOP_CLEAR : SDL_GPU_LOADOP_DONT_CARE,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* sharpeningPass =
        SDL_BeginGPURenderPass(commandBuffer, &sharpeningTargetInformation, 1U, nullptr);
    if (sharpeningPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport gpuViewport{
        static_cast<float>(framePlan.displayViewport.x),
        static_cast<float>(framePlan.displayViewport.y),
        static_cast<float>(framePlan.displayViewport.w),
        static_cast<float>(framePlan.displayViewport.h),
        0.0f,
        1.0f,
    };
    SDL_SetGPUViewport(sharpeningPass, &gpuViewport);
    SDL_SetGPUScissor(sharpeningPass, &framePlan.displayViewport);

    const TemporalSharpeningUniforms sharpeningUniforms{
        .displayViewportOriginAndExtent = {static_cast<std::uint32_t>(framePlan.displayViewport.x),
                                           static_cast<std::uint32_t>(framePlan.displayViewport.y), displayWidth,
                                           displayHeight},
        .backingDimensionsAndFlags = {framePlan.backingWidthPixels, framePlan.backingHeightPixels,
                                      framePlan.sharpeningStrength > 1.0e-4f ? 1U : 0U, 0U},
        .sharpeningParameters = {framePlan.sharpeningStrength, temporalSuperResolutionMaximumLinearRadiance,
                                 inverseBackingWidth, inverseBackingHeight},
    };
    const SDL_GPUTextureSamplerBinding historySamplerBinding{currentHistoryColorOutputTexture, nearestClampSampler};
    SDL_BindGPUGraphicsPipeline(sharpeningPass, sharpeningPipeline);
    SDL_BindGPUFragmentSamplers(sharpeningPass, 0U, &historySamplerBinding, 1U);
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &sharpeningUniforms, sizeof(sharpeningUniforms));
    device::drawGpuPrimitives(sharpeningPass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(sharpeningPass);
    return true;
}

} // namespace derivean::render::temporalSuperResolution::detail
