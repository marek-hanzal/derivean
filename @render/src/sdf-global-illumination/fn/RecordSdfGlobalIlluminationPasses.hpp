#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sdf-global-illumination/constant/SdfGlobalIlluminationSettings.hpp"
#include "sdf-global-illumination/schema/SdfGlobalIlluminationResources.hpp"
#include "sdf-global-illumination/schema/SdfGlobalIlluminationUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <glm/mat4x4.hpp>

namespace derivean::render::sdfGlobalIllumination::detail {

[[nodiscard]] inline SdfGlobalIlluminationUniforms buildSdfGlobalIlluminationUniforms(
    const SdfGlobalIlluminationResources& resources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const glm::mat4& previousUnjitteredViewProjectionInCurrentChart, std::uint32_t frameSequenceIndex,
    std::uint32_t accumulatedHistoryFrameCount, bool temporalActive, bool resetHistory, bool hasClipmapRadiance,
    bool hasThermalEmission) noexcept {
    const std::uint32_t targetWidth = std::max(resources.targetWidthPixels, 1U);
    const std::uint32_t targetHeight = std::max(resources.targetHeightPixels, 1U);
    const std::uint32_t halfWidth = std::max(resources.halfWidthPixels, 1U);
    const std::uint32_t halfHeight = std::max(resources.halfHeightPixels, 1U);

    const std::uint32_t viewportOriginX = cameraFrameUniforms.targetAndViewportDimensions.z;
    const std::uint32_t viewportOriginY = cameraFrameUniforms.targetAndViewportDimensions.w;
    const std::uint32_t viewportWidth = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeight = cameraFrameUniforms.viewportExtentAndReserved.y;

    const std::uint32_t minimumActiveHalfX = std::min(viewportOriginX / 2U, halfWidth - 1U);
    const std::uint32_t minimumActiveHalfY = std::min(viewportOriginY / 2U, halfHeight - 1U);
    const std::uint32_t maximumActiveHalfX =
        viewportWidth > 0U ? std::min((viewportOriginX + viewportWidth - 1U) / 2U, halfWidth - 1U) : (halfWidth - 1U);
    const std::uint32_t maximumActiveHalfY =
        viewportHeight > 0U ? std::min((viewportOriginY + viewportHeight - 1U) / 2U, halfHeight - 1U)
                            : (halfHeight - 1U);

    const std::uint32_t flags = (temporalActive ? sdfGlobalIlluminationFlagTemporalActive : 0U) |
                                (resetHistory ? sdfGlobalIlluminationFlagResetHistory : 0U) |
                                (hasClipmapRadiance ? sdfGlobalIlluminationFlagHasClipmapRadiance : 0U) |
                                (hasThermalEmission ? sdfGlobalIlluminationFlagHasThermalEmission : 0U);

    return SdfGlobalIlluminationUniforms{
        .halfDimensionsAndFlags = {halfWidth, halfHeight, frameSequenceIndex, flags},
        .activeHalfViewportBounds = {minimumActiveHalfX, minimumActiveHalfY, maximumActiveHalfX, maximumActiveHalfY},
        .inverseHalfSizeAndParameters =
            {
                1.0f / static_cast<float>(halfWidth),
                1.0f / static_cast<float>(halfHeight),
                static_cast<float>(accumulatedHistoryFrameCount),
                sdfGlobalIlluminationBandAMaximumDistanceMeters,
            },
        .coneTracingParameters =
            {
                sdfGlobalIlluminationMaximumConeReachMeters,
                sdfGlobalIlluminationConeTangentHalfAperture,
                sdfGlobalIlluminationTemporalMinimumBlendWeight,
                0.0f,
            },
        .motionVectorScaleAndInverseTargetSize =
            {
                static_cast<float>(targetWidth) / static_cast<float>(2U * halfWidth),
                static_cast<float>(targetHeight) / static_cast<float>(2U * halfHeight),
                1.0f / static_cast<float>(targetWidth),
                1.0f / static_cast<float>(targetHeight),
            },
        .previousClipDepthRow =
            {
                previousUnjitteredViewProjectionInCurrentChart[0][3],
                previousUnjitteredViewProjectionInCurrentChart[1][3],
                previousUnjitteredViewProjectionInCurrentChart[2][3],
                previousUnjitteredViewProjectionInCurrentChart[3][3],
            },
    };
}

[[nodiscard]] inline bool recordTraceSdfGlobalIlluminationPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* tracePipeline, SDL_GPUSampler* linearClampSampler,
    SDL_GPUTexture* brickAtlasTexture, SDL_GPUTexture* indirectionClipmapTexture,
    SDL_GPUTexture* clipmapHeightRadianceTexture, SDL_GPUTexture* clipmapHeightEmissionTexture,
    SDL_GPUSampler* clipmapSampler, SDL_GPUBuffer* visibilityDepthBuffer, SDL_GPUBuffer* resolvedSurfaceBuffer,
    SDL_GPUTexture* rawRadianceAndSkyOutput, SDL_GPUTexture* currentGuideOutput,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
    const SdfGlobalIlluminationUniforms& globalIlluminationUniforms, double& encodeMillisecondsOut) noexcept {
    const auto started = std::chrono::steady_clock::now();
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputBindings{{
        {.texture = rawRadianceAndSkyOutput, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = currentGuideOutput, .mip_level = 0U, .layer = 0U, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(
        commandBuffer, outputBindings.data(), static_cast<std::uint32_t>(outputBindings.size()), nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 3U> samplerBindings{{
        {brickAtlasTexture, linearClampSampler},
        {clipmapHeightRadianceTexture, clipmapSampler},
        {clipmapHeightEmissionTexture, clipmapSampler},
    }};
    const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{visibilityDepthBuffer, resolvedSurfaceBuffer};
    SDL_BindGPUComputePipeline(computePass, tracePipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, samplerBindings.data(),
                               static_cast<std::uint32_t>(samplerBindings.size()));
    SDL_BindGPUComputeStorageTextures(computePass, 0U, &indirectionClipmapTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                     static_cast<std::uint32_t>(readOnlyBuffers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 3U, &globalIlluminationUniforms, sizeof(globalIlluminationUniforms));
    SDL_DispatchGPUCompute(
        computePass, computeSdfGlobalIlluminationGroupCount(globalIlluminationUniforms.halfDimensionsAndFlags.x),
        computeSdfGlobalIlluminationGroupCount(globalIlluminationUniforms.halfDimensionsAndFlags.y), 1U);
    SDL_EndGPUComputePass(computePass);
    encodeMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

[[nodiscard]] inline bool recordFilterSdfGlobalIlluminationPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* filterPipeline, SDL_GPUSampler* linearClampSampler,
    SDL_GPUSampler* nearestClampSampler, SDL_GPUTexture* rawRadianceAndSkyTexture,
    SDL_GPUTexture* previousHistoryRadianceTexture, SDL_GPUTexture* temporalMotionVectorTexture,
    SDL_GPUTexture* currentGuideTexture, SDL_GPUTexture* previousGuideTexture,
    SDL_GPUTexture* resolvedHistoryOutputTexture, const SdfGlobalIlluminationUniforms& globalIlluminationUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    double& encodeMillisecondsOut) noexcept {
    const auto started = std::chrono::steady_clock::now();
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{
        .texture = resolvedHistoryOutputTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTextureSamplerBinding, 3U> samplerBindings{{
        {rawRadianceAndSkyTexture, nearestClampSampler},
        {previousHistoryRadianceTexture, linearClampSampler},
        {temporalMotionVectorTexture, nearestClampSampler},
    }};
    const std::array<SDL_GPUTexture*, 2U> readOnlyStorageTextures{currentGuideTexture, previousGuideTexture};
    SDL_BindGPUComputePipeline(computePass, filterPipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, samplerBindings.data(),
                               static_cast<std::uint32_t>(samplerBindings.size()));
    SDL_BindGPUComputeStorageTextures(computePass, 0U, readOnlyStorageTextures.data(),
                                      static_cast<std::uint32_t>(readOnlyStorageTextures.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &globalIlluminationUniforms, sizeof(globalIlluminationUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_DispatchGPUCompute(
        computePass, computeSdfGlobalIlluminationGroupCount(globalIlluminationUniforms.halfDimensionsAndFlags.x),
        computeSdfGlobalIlluminationGroupCount(globalIlluminationUniforms.halfDimensionsAndFlags.y), 1U);
    SDL_EndGPUComputePass(computePass);
    encodeMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

} // namespace derivean::render::sdfGlobalIllumination::detail
