#pragma once

#include "temporal-antialiasing/constant/TemporalAntialiasingSettings.hpp"
#include "temporal-antialiasing/fn/TemporalAntialiasingResourceHelpers.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingFrameUniforms.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingPreparedFrame.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cstdint>

namespace derivean::render::temporalAntialiasing::detail {

[[nodiscard]] inline TemporalAntialiasingFrameUniforms buildTemporalAntialiasingFrameUniforms(
    const TemporalAntialiasingPreparedFrame& preparedFrame,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const TemporalAntialiasingResources& resources, std::uint32_t frameSequenceIndex, bool hasVisibilityDepth,
    bool hasPostOpaqueDepth) noexcept {
    const std::uint32_t targetWidthPixels = preparedFrame.cameraSnapshot.targetWidthPixels;
    const std::uint32_t targetHeightPixels = preparedFrame.cameraSnapshot.targetHeightPixels;
    const std::uint32_t depthSourceFlags = (hasVisibilityDepth ? temporalDepthSourceVisibilityBufferBit : 0U) |
                                           (hasPostOpaqueDepth ? temporalDepthSourcePostOpaqueTextureBit : 0U);
    return TemporalAntialiasingFrameUniforms{
        .previousUnjitteredViewProjectionInCurrentChart = preparedFrame.previousUnjitteredViewProjectionInCurrentChart,
        .viewLookAndNearPlaneMeters = cameraFrameUniforms.viewLookAndNearPlaneMeters,
        .viewRightScaledAndFarPlaneMeters = cameraFrameUniforms.viewRightScaledAndFarPlaneMeters,
        .viewUpScaledAndReserved = cameraFrameUniforms.viewUpScaledAndReserved,
        .viewportOriginAndInverseSize = cameraFrameUniforms.viewportOriginAndInverseSize,
        .subPixelJitterNormalizedDeviceAndInverseTargetSize =
            {
                preparedFrame.subPixelJitterNormalizedDevice.x,
                preparedFrame.subPixelJitterNormalizedDevice.y,
                1.0f / static_cast<float>(targetWidthPixels),
                1.0f / static_cast<float>(targetHeightPixels),
            },
        .targetAndViewportDimensions = cameraFrameUniforms.targetAndViewportDimensions,
        .viewportAndHalfResolutionDimensions =
            {
                cameraFrameUniforms.viewportExtentAndReserved.x,
                cameraFrameUniforms.viewportExtentAndReserved.y,
                resources.halfWidthPixels,
                resources.halfHeightPixels,
            },
        .temporalFlagsAndCounters =
            {
                preparedFrame.resetHistory ? 1U : 0U,
                frameSequenceIndex,
                depthSourceFlags,
                preparedFrame.accumulatedHistoryFrameCount,
            },
        .resolveTuningParameters =
            {
                temporalAntialiasingVarianceGammaStatic,
                temporalAntialiasingVarianceGammaMoving,
                temporalAntialiasingMinimumCurrentSampleBlendWeight,
                temporalAntialiasingMaximumCurrentSampleBlendWeight,
            },
    };
}

[[nodiscard]] inline bool recordTemporalMotionVectorComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* pipeline, SDL_GPUSampler* nearestClampSampler,
    SDL_GPUTexture* previousHalfResolutionDepthTexture, SDL_GPUTexture* boundPostOpaqueDepthTexture,
    SDL_GPUBuffer* boundVisibilityDepthBuffer, const TemporalAntialiasingResources& resources,
    SDL_GPUTexture* currentHalfResolutionDepthTexture, const TemporalAntialiasingFrameUniforms& frameUniforms,
    double& encodeMillisecondsOut) noexcept {
    const auto started = std::chrono::steady_clock::now();
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputBindings{{
        {.texture = resources.motionVectorTexture, .mip_level = 0U, .layer = 0U, .cycle = false},
        {.texture = resources.disocclusionConfidenceTexture, .mip_level = 0U, .layer = 0U, .cycle = false},
        {.texture = currentHalfResolutionDepthTexture, .mip_level = 0U, .layer = 0U, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(
        commandBuffer, outputBindings.data(), static_cast<std::uint32_t>(outputBindings.size()), nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 2U> samplerBindings{{
        {previousHalfResolutionDepthTexture, nearestClampSampler},
        {boundPostOpaqueDepthTexture, nearestClampSampler},
    }};
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, samplerBindings.data(),
                               static_cast<std::uint32_t>(samplerBindings.size()));
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &boundVisibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_DispatchGPUCompute(computePass, computeTemporalDispatchGroupCount(resources.halfWidthPixels),
                           computeTemporalDispatchGroupCount(resources.halfHeightPixels), 1U);
    SDL_EndGPUComputePass(computePass);
    encodeMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

[[nodiscard]] inline bool recordTemporalResolveComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* pipeline, SDL_GPUSampler* nearestClampSampler,
    SDL_GPUSampler* linearClampSampler, SDL_GPUTexture* currentSceneColorTexture,
    SDL_GPUTexture* previousHistoryColorTexture, SDL_GPUTexture* previousHalfResolutionDepthTexture,
    SDL_GPUTexture* boundPostOpaqueDepthTexture, SDL_GPUBuffer* boundVisibilityDepthBuffer,
    SDL_GPUTexture* resolvedHistoryColorTexture, const TemporalAntialiasingFrameUniforms& frameUniforms,
    double& encodeMillisecondsOut) noexcept {
    const auto started = std::chrono::steady_clock::now();
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{
        .texture = resolvedHistoryColorTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 4U> samplerBindings{{
        {currentSceneColorTexture, nearestClampSampler},
        {previousHistoryColorTexture, linearClampSampler},
        {previousHalfResolutionDepthTexture, nearestClampSampler},
        {boundPostOpaqueDepthTexture, nearestClampSampler},
    }};
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, samplerBindings.data(),
                               static_cast<std::uint32_t>(samplerBindings.size()));
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &boundVisibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_DispatchGPUCompute(computePass, computeTemporalDispatchGroupCount(frameUniforms.targetAndViewportDimensions.x),
                           computeTemporalDispatchGroupCount(frameUniforms.targetAndViewportDimensions.y), 1U);
    SDL_EndGPUComputePass(computePass);
    encodeMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

} // namespace derivean::render::temporalAntialiasing::detail
