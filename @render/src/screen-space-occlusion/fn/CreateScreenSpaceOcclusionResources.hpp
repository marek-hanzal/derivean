#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "screen-space-occlusion/constant/ScreenSpaceOcclusionSettings.hpp"
#include "screen-space-occlusion/schema/ScreenSpaceOcclusionComputeUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <optional>

namespace derivean::render::world {

[[nodiscard]] inline SDL_GPUTexture* createScreenSpaceOcclusionTexture2d(SDL_GPUDevice* device,
                                                                         std::uint32_t widthPixels,
                                                                         std::uint32_t heightPixels,
                                                                         SDL_GPUTextureFormat format) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline SDL_GPUTextureFormat selectFilteredScreenOcclusionFormat(SDL_GPUDevice* device) noexcept {
    constexpr SDL_GPUTextureUsageFlags requiredUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R8_UNORM, SDL_GPU_TEXTURETYPE_2D, requiredUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R8_UNORM;
    }
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, SDL_GPU_TEXTURETYPE_2D, requiredUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
    }
    return SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
}

[[nodiscard]] inline SDL_GPUTexture* createSinglePixelWhiteOcclusionFallback(
    const device::GraphicsDevice& graphicsDevice) noexcept {
    constexpr std::array<std::uint8_t, 4U> whitePixel{255U, 255U, 255U, 255U};
    return graphicsDevice.createTextureRgba8(whitePixel.data(), 1U, 1U);
}

[[nodiscard]] inline ScreenSpaceOcclusionComputeUniforms buildScreenSpaceOcclusionComputeUniforms(
    std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels, std::uint32_t halfWidthPixels,
    std::uint32_t halfHeightPixels, const std::optional<SDL_Rect>& viewport, float verticalFieldOfViewRadians,
    float aspectRatio, float nearPlaneMeters, float farPlaneMeters) noexcept {
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const float viewportOriginX = hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f;
    const float viewportOriginY = hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f;
    const float viewportWidthPixels =
        hasCustomViewport ? static_cast<float>(viewport->w) : static_cast<float>(depthWidthPixels);
    const float viewportHeightPixels =
        hasCustomViewport ? static_cast<float>(viewport->h) : static_cast<float>(depthHeightPixels);
    const float tangentHalfVertical = std::tan(0.5f * std::max(verticalFieldOfViewRadians, 0.05f));
    const float tangentHalfHorizontal = tangentHalfVertical * std::clamp(aspectRatio, 0.25f, 8.0f);
    return ScreenSpaceOcclusionComputeUniforms{
        .viewportOriginAndInverseSize =
            {
                viewportOriginX,
                viewportOriginY,
                1.0f / std::max(viewportWidthPixels, 1.0f),
                1.0f / std::max(viewportHeightPixels, 1.0f),
            },
        .depthTargetSizeAndInverseSize =
            {
                static_cast<float>(depthWidthPixels),
                static_cast<float>(depthHeightPixels),
                1.0f / static_cast<float>(depthWidthPixels),
                1.0f / static_cast<float>(depthHeightPixels),
            },
        .projectionTangentsAndPlanes = {tangentHalfHorizontal, tangentHalfVertical, nearPlaneMeters, farPlaneMeters},
        .radiusAndScreenLimits =
            {
                screenSpaceOcclusionWorldRadiusMeters,
                screenSpaceOcclusionMinimumScreenRadiusPixels,
                screenSpaceOcclusionMaximumScreenRadiusPixels,
                viewportHeightPixels,
            },
        .distanceFadeBoundsAndReserved =
            {
                screenSpaceOcclusionFadeStartMeters,
                screenSpaceOcclusionFadeEndMeters,
                0.0f,
                0.0f,
            },
        .halfResolutionDimensions = {halfWidthPixels, halfHeightPixels, 0U, 0U},
    };
}

[[nodiscard]] inline bool dispatchSingleSamplerOcclusionComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* pipeline, SDL_GPUTexture* sourceTexture,
    SDL_GPUSampler* sourceSampler, SDL_GPUTexture* outputTexture, const void* uniformData,
    std::uint32_t uniformByteCount, std::uint32_t groupCountX, std::uint32_t groupCountY) noexcept {
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{outputTexture, 0U, 0U, true, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding sourceBinding{sourceTexture, sourceSampler};
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeSamplers(computePass, 0U, &sourceBinding, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, uniformData, uniformByteCount);
    SDL_DispatchGPUCompute(computePass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

[[nodiscard]] inline bool dispatchVisibilityDepthOcclusionComputePass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* pipeline, SDL_GPUBuffer* visibilityDepthBuffer,
    SDL_GPUTexture* outputTexture, const void* uniformData, std::uint32_t uniformByteCount, std::uint32_t groupCountX,
    std::uint32_t groupCountY) noexcept {
    const SDL_GPUStorageTextureReadWriteBinding outputBinding{outputTexture, 0U, 0U, true, 0U, 0U, 0U};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &outputBinding, 1U, nullptr, 0U);
    if (computePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, pipeline);
    SDL_BindGPUComputeStorageBuffers(computePass, 0U, &visibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, uniformData, uniformByteCount);
    SDL_DispatchGPUCompute(computePass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

} // namespace derivean::render::world
