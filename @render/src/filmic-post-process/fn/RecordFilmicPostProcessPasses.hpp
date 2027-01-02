#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "filmic-post-process/fn/CreateFilmicPostProcessResources.hpp"
#include "filmic-post-process/schema/FilmicPostProcessParameters.hpp"
#include "filmic-post-process/schema/FilmicPostProcessUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>

namespace derivean::render::filmicPostProcess::detail {

struct BloomMipTarget {
    SDL_GPUTexture* texture = nullptr;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
};

[[nodiscard]] inline bool recordLuminanceHistogramAndEyeAdaptation(
    SDL_GPUCommandBuffer* commands, SDL_GPUComputePipeline* histogramBuildPipeline,
    SDL_GPUComputePipeline* eyeAdaptationResolvePipeline, SDL_GPUTexture* hdrSceneTexture,
    SDL_GPUSampler* linearClampSampler, SDL_GPUBuffer* luminanceHistogramBuffer,
    SDL_GPUBuffer* eyeAdaptationStateBuffer, std::uint32_t sceneWidthPixels, std::uint32_t sceneHeightPixels,
    const std::optional<SDL_Rect>& viewport, const FilmicPostProcessParameters& parameters,
    bool forceSnapNextFrame) noexcept {
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t originX =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(std::max(viewport->x, 0)), sceneWidthPixels - 1U) : 0U;
    const std::uint32_t originY =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(std::max(viewport->y, 0)), sceneHeightPixels - 1U) : 0U;
    const std::uint32_t extentWidth =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(viewport->w), sceneWidthPixels - originX)
                          : sceneWidthPixels;
    const std::uint32_t extentHeight =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(viewport->h), sceneHeightPixels - originY)
                          : sceneHeightPixels;
    const std::uint32_t sampleStride = (extentWidth >= 640U && extentHeight >= 360U) ? 2U : 1U;
    const std::uint32_t sampledWidth = (extentWidth + sampleStride - 1U) / sampleStride;
    const std::uint32_t sampledHeight = (extentHeight + sampleStride - 1U) / sampleStride;

    const SDL_GPUStorageBufferReadWriteBinding histogramWriteBinding{luminanceHistogramBuffer, false, 0U, 0U, 0U};
    SDL_GPUComputePass* histogramPass = SDL_BeginGPUComputePass(commands, nullptr, 0U, &histogramWriteBinding, 1U);
    if (histogramPass == nullptr) {
        return false;
    }
    const LuminanceHistogramBuildUniforms buildUniforms{
        .viewportOriginAndExtent = {originX, originY, extentWidth, extentHeight},
        .logLuminanceRangeAndInverseDimensions =
            {
                histogramMinimumLog2Luminance,
                1.0f / histogramLog2LuminanceSpan,
                1.0f / static_cast<float>(sceneWidthPixels),
                1.0f / static_cast<float>(sceneHeightPixels),
            },
        .samplingDimensionsAndStride = {sampleStride, sceneWidthPixels, sceneHeightPixels, 0U},
    };
    const SDL_GPUTextureSamplerBinding sceneBinding{hdrSceneTexture, linearClampSampler};
    SDL_BindGPUComputePipeline(histogramPass, histogramBuildPipeline);
    SDL_BindGPUComputeSamplers(histogramPass, 0U, &sceneBinding, 1U);
    SDL_PushGPUComputeUniformData(commands, 0U, &buildUniforms, sizeof(buildUniforms));
    SDL_DispatchGPUCompute(histogramPass,
                           computeFilmicDispatchGroupCount(sampledWidth, luminanceHistogramThreadGroupSize),
                           computeFilmicDispatchGroupCount(sampledHeight, luminanceHistogramThreadGroupSize), 1U);
    SDL_EndGPUComputePass(histogramPass);

    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> resolveBindings{{
        {luminanceHistogramBuffer, false, 0U, 0U, 0U},
        {eyeAdaptationStateBuffer, false, 0U, 0U, 0U},
    }};
    SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commands, nullptr, 0U, resolveBindings.data(),
                                                              static_cast<std::uint32_t>(resolveBindings.size()));
    if (resolvePass == nullptr) {
        return false;
    }
    const bool snapNow =
        parameters.snapExposureImmediately || forceSnapNextFrame || parameters.frameDeltaSeconds <= 0.0f;
    const std::uint32_t packedFlags = 1U | (snapNow ? 2U : 0U);
    const EyeAdaptationResolveUniforms resolveUniforms{
        .logLuminanceAndPercentiles =
            {
                histogramMinimumLog2Luminance,
                histogramLog2LuminanceSpan,
                parameters.lowHistogramPercentile,
                parameters.highHistogramPercentile,
            },
        .adaptationTimingAndKey =
            {
                std::max(parameters.frameDeltaSeconds, 0.0f),
                parameters.darkToLightAdaptationTimeConstantSeconds,
                parameters.lightToDarkAdaptationTimeConstantSeconds,
                parameters.targetKeyLuminance,
            },
        .exposureLimitsAndFlags =
            {
                parameters.minimumExposureScale,
                parameters.maximumExposureScale,
                parameters.manualExposureScale,
                static_cast<float>(packedFlags),
            },
    };
    SDL_BindGPUComputePipeline(resolvePass, eyeAdaptationResolvePipeline);
    SDL_PushGPUComputeUniformData(commands, 0U, &resolveUniforms, sizeof(resolveUniforms));
    SDL_DispatchGPUCompute(resolvePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(resolvePass);
    return true;
}

[[nodiscard]] inline bool recordDualKawaseBloomPyramid(
    SDL_GPUCommandBuffer* commands, SDL_GPUComputePipeline* downsamplePipeline,
    SDL_GPUGraphicsPipeline* upsamplePipeline, SDL_GPUTexture* hdrSceneTexture,
    const std::array<BloomMipTarget, dualKawaseBloomMipCount>& bloomMips, SDL_GPUSampler* linearClampSampler,
    SDL_GPUBuffer* eyeAdaptationStateBuffer, std::uint32_t sceneWidthPixels, std::uint32_t sceneHeightPixels,
    const std::optional<SDL_Rect>& viewport, const FilmicPostProcessParameters& parameters) noexcept {
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const bool clampToOriginViewport = hasCustomViewport && viewport->x == 0 && viewport->y == 0;
    const std::uint32_t activeSceneOriginX =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(std::max(viewport->x, 0)), sceneWidthPixels - 1U) : 0U;
    const std::uint32_t activeSceneOriginY =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(std::max(viewport->y, 0)), sceneHeightPixels - 1U) : 0U;
    const std::uint32_t activeSceneWidthPixels =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(viewport->w), sceneWidthPixels - activeSceneOriginX)
                          : sceneWidthPixels;
    const std::uint32_t activeSceneHeightPixels =
        hasCustomViewport ? std::min(static_cast<std::uint32_t>(viewport->h), sceneHeightPixels - activeSceneOriginY)
                          : sceneHeightPixels;

    std::array<std::uint32_t, dualKawaseBloomMipCount> writtenMipWidths{};
    std::array<std::uint32_t, dualKawaseBloomMipCount> writtenMipHeights{};
    SDL_GPUTexture* sourceTexture = hdrSceneTexture;
    glm::vec4 validSourceCoordinateBounds =
        computeValidSourceTextureCoordinateBounds(sceneWidthPixels, sceneHeightPixels, activeSceneOriginX,
                                                  activeSceneOriginY, activeSceneWidthPixels, activeSceneHeightPixels);
    for (std::size_t mipIndex = 0U; mipIndex < dualKawaseBloomMipCount; ++mipIndex) {
        const BloomMipTarget& destinationMip = bloomMips[mipIndex];
        // Bind with cycle = false so aliased render-graph transient textures reuse physical memory in-place with zero
        // hidden SDL_GPU ring-buffer duplication while compute pass transitions preserve strict read-before-write
        // order.
        const SDL_GPUStorageTextureReadWriteBinding outputBinding{destinationMip.texture, 0U, 0U, false, 0U, 0U, 0U};
        SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commands, &outputBinding, 1U, nullptr, 0U);
        if (computePass == nullptr) {
            return false;
        }
        const std::uint32_t dispatchWidthPixels =
            clampToOriginViewport
                ? std::min(destinationMip.widthPixels, std::max(1U, (activeSceneWidthPixels >> (mipIndex + 1U)) + 4U))
                : destinationMip.widthPixels;
        const std::uint32_t dispatchHeightPixels =
            clampToOriginViewport
                ? std::min(destinationMip.heightPixels, std::max(1U, (activeSceneHeightPixels >> (mipIndex + 1U)) + 4U))
                : destinationMip.heightPixels;
        writtenMipWidths[mipIndex] = dispatchWidthPixels;
        writtenMipHeights[mipIndex] = dispatchHeightPixels;
        const DualKawaseDownsampleUniforms downsampleUniforms{
            .inverseDestinationAndFlags =
                {
                    1.0f / static_cast<float>(destinationMip.widthPixels),
                    1.0f / static_cast<float>(destinationMip.heightPixels),
                    mipIndex == 0U ? 1.0f : 0.0f,
                    maximumSafeHalfFloatRadiance,
                },
            .thresholdAndKnee =
                {
                    defaultDualKawaseBloomThresholdRadiance,
                    defaultDualKawaseBloomThresholdRadiance - defaultDualKawaseBloomSoftKneeRadiance,
                    2.0f * defaultDualKawaseBloomSoftKneeRadiance,
                    0.25f / defaultDualKawaseBloomSoftKneeRadiance,
                },
            .destinationDimensionsAndFlags = {dispatchWidthPixels, dispatchHeightPixels,
                                              parameters.autoExposureEnabled ? 1U : 0U, 0U},
            .exposureParameters = {parameters.manualExposureScale, 0.0f, 0.0f, 0.0f},
            .validSourceCoordinateBounds = validSourceCoordinateBounds,
        };
        const SDL_GPUTextureSamplerBinding sourceBinding{sourceTexture, linearClampSampler};
        SDL_BindGPUComputePipeline(computePass, downsamplePipeline);
        SDL_BindGPUComputeSamplers(computePass, 0U, &sourceBinding, 1U);
        SDL_BindGPUComputeStorageBuffers(computePass, 0U, &eyeAdaptationStateBuffer, 1U);
        SDL_PushGPUComputeUniformData(commands, 0U, &downsampleUniforms, sizeof(downsampleUniforms));
        SDL_DispatchGPUCompute(computePass,
                               computeFilmicDispatchGroupCount(dispatchWidthPixels, filmicComputeThreadGroupSize),
                               computeFilmicDispatchGroupCount(dispatchHeightPixels, filmicComputeThreadGroupSize), 1U);
        SDL_EndGPUComputePass(computePass);
        sourceTexture = destinationMip.texture;
        validSourceCoordinateBounds = computeValidSourceTextureCoordinateBounds(
            destinationMip.widthPixels, destinationMip.heightPixels, 0U, 0U, dispatchWidthPixels, dispatchHeightPixels);
    }

    for (std::size_t mipIndex = dualKawaseBloomMipCount - 1U; mipIndex > 0U; --mipIndex) {
        const BloomMipTarget& coarseMip = bloomMips[mipIndex];
        const BloomMipTarget& fineMip = bloomMips[mipIndex - 1U];
        const SDL_GPUColorTargetInfo upsampleTarget{
            .texture = fineMip.texture,
            .load_op = SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
        };
        SDL_GPURenderPass* upsamplePass = SDL_BeginGPURenderPass(commands, &upsampleTarget, 1U, nullptr);
        if (upsamplePass == nullptr) {
            return false;
        }
        const std::uint32_t dispatchWidthPixels = writtenMipWidths[mipIndex - 1U];
        const std::uint32_t dispatchHeightPixels = writtenMipHeights[mipIndex - 1U];
        if (clampToOriginViewport &&
            (dispatchWidthPixels < fineMip.widthPixels || dispatchHeightPixels < fineMip.heightPixels)) {
            const SDL_Rect scissorRectangle{0, 0, static_cast<int>(dispatchWidthPixels),
                                            static_cast<int>(dispatchHeightPixels)};
            SDL_SetGPUScissor(upsamplePass, &scissorRectangle);
        }
        const DualKawaseUpsampleUniforms upsampleUniforms{
            .inverseDestinationAndScatterWeight =
                {
                    1.0f / static_cast<float>(fineMip.widthPixels),
                    1.0f / static_cast<float>(fineMip.heightPixels),
                    defaultDualKawaseUpsampleScatterWeight,
                    defaultDualKawaseFilterRadiusTexels,
                },
            .destinationDimensions = {dispatchWidthPixels, dispatchHeightPixels, 0U, 0U},
            .validSourceCoordinateBounds =
                computeValidSourceTextureCoordinateBounds(coarseMip.widthPixels, coarseMip.heightPixels, 0U, 0U,
                                                          writtenMipWidths[mipIndex], writtenMipHeights[mipIndex]),
        };
        const SDL_GPUTextureSamplerBinding coarseBinding{coarseMip.texture, linearClampSampler};
        SDL_BindGPUGraphicsPipeline(upsamplePass, upsamplePipeline);
        SDL_BindGPUFragmentSamplers(upsamplePass, 0U, &coarseBinding, 1U);
        SDL_PushGPUFragmentUniformData(commands, 0U, &upsampleUniforms, sizeof(upsampleUniforms));
        device::drawGpuPrimitives(upsamplePass, 3U, 1U, 0U, 0U);
        SDL_EndGPURenderPass(upsamplePass);
    }
    return true;
}

} // namespace derivean::render::filmicPostProcess::detail
