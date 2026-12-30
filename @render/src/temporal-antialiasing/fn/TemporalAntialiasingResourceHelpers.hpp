#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "temporal-antialiasing/constant/TemporalAntialiasingSettings.hpp"
#include "temporal-antialiasing/schema/TemporalAntialiasingResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdint>

namespace derivean::render::temporalAntialiasing::detail {

inline constexpr SDL_GPUTextureUsageFlags temporalComputeStorageSampledUsage =
    SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;

[[nodiscard]] constexpr std::uint32_t computeTemporalDispatchGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + temporalAntialiasingComputeThreadGroupSize - 1U) /
           temporalAntialiasingComputeThreadGroupSize;
}

[[nodiscard]] inline SDL_GPUTextureFormat resolveTemporalHistoryColorFormat(SDL_GPUDevice* device) noexcept {
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT, SDL_GPU_TEXTURETYPE_2D,
                                     temporalComputeStorageSampledUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT;
    }
    return SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
}

[[nodiscard]] inline SDL_GPUTextureFormat resolveTemporalMotionVectorFormat(SDL_GPUDevice* device) noexcept {
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT, SDL_GPU_TEXTURETYPE_2D,
                                     temporalComputeStorageSampledUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R16G16_FLOAT;
    }
    return SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT;
}

[[nodiscard]] inline SDL_GPUTextureFormat resolveTemporalDisocclusionConfidenceFormat(SDL_GPUDevice* device) noexcept {
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R8_UNORM, SDL_GPU_TEXTURETYPE_2D,
                                     temporalComputeStorageSampledUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R8_UNORM;
    }
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, SDL_GPU_TEXTURETYPE_2D,
                                     temporalComputeStorageSampledUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
    }
    return SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
}

[[nodiscard]] inline SDL_GPUTextureFormat resolveTemporalLinearDepthFormat(SDL_GPUDevice* device) noexcept {
    if (SDL_GPUTextureSupportsFormat(device, SDL_GPU_TEXTUREFORMAT_R16_FLOAT, SDL_GPU_TEXTURETYPE_2D,
                                     temporalComputeStorageSampledUsage)) {
        return SDL_GPU_TEXTUREFORMAT_R16_FLOAT;
    }
    return SDL_GPU_TEXTUREFORMAT_R32_FLOAT;
}

inline void releaseTemporalAntialiasingResources(SDL_GPUDevice* device,
                                                 TemporalAntialiasingResources& resources) noexcept {
    for (SDL_GPUTexture*& historyTexture : resources.historyColorTextures) {
        device::releaseTextureIfValid(device, historyTexture);
    }
    device::releaseTextureIfValid(device, resources.motionVectorTexture);
    device::releaseTextureIfValid(device, resources.disocclusionConfidenceTexture);
    for (SDL_GPUTexture*& depthTexture : resources.halfResolutionLinearDepthTextures) {
        device::releaseTextureIfValid(device, depthTexture);
    }
    resources = {};
}

[[nodiscard]] inline bool ensureTemporalAntialiasingResourcesAllocated(
    SDL_GPUDevice* device, std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    TemporalAntialiasingResources& resources) noexcept {
    if (device == nullptr || targetWidthPixels == 0U || targetHeightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(targetWidthPixels, targetHeightPixels)) {
        return true;
    }
    releaseTemporalAntialiasingResources(device, resources);

    const std::uint32_t halfWidthPixels = std::max(1U, (targetWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (targetHeightPixels + 1U) / 2U);
    const SDL_GPUTextureFormat historyFormat = resolveTemporalHistoryColorFormat(device);
    const SDL_GPUTextureFormat motionFormat = resolveTemporalMotionVectorFormat(device);
    const SDL_GPUTextureFormat confidenceFormat = resolveTemporalDisocclusionConfidenceFormat(device);
    const SDL_GPUTextureFormat depthFormat = resolveTemporalLinearDepthFormat(device);

    resources.historyColorTextures[0U] = device::createTexture2d(device, targetWidthPixels, targetHeightPixels,
                                                                 historyFormat, temporalComputeStorageSampledUsage);
    resources.historyColorTextures[1U] = device::createTexture2d(device, targetWidthPixels, targetHeightPixels,
                                                                 historyFormat, temporalComputeStorageSampledUsage);
    resources.motionVectorTexture = device::createTexture2d(device, halfWidthPixels, halfHeightPixels, motionFormat,
                                                            temporalComputeStorageSampledUsage);
    resources.disocclusionConfidenceTexture = device::createTexture2d(
        device, halfWidthPixels, halfHeightPixels, confidenceFormat, temporalComputeStorageSampledUsage);
    resources.halfResolutionLinearDepthTextures[0U] = device::createTexture2d(
        device, halfWidthPixels, halfHeightPixels, depthFormat, temporalComputeStorageSampledUsage);
    resources.halfResolutionLinearDepthTextures[1U] = device::createTexture2d(
        device, halfWidthPixels, halfHeightPixels, depthFormat, temporalComputeStorageSampledUsage);

    if (resources.historyColorTextures[0U] == nullptr || resources.historyColorTextures[1U] == nullptr ||
        resources.motionVectorTexture == nullptr || resources.disocclusionConfidenceTexture == nullptr ||
        resources.halfResolutionLinearDepthTextures[0U] == nullptr ||
        resources.halfResolutionLinearDepthTextures[1U] == nullptr) {
        releaseTemporalAntialiasingResources(device, resources);
        return false;
    }

    resources.historyColorFormat = historyFormat;
    resources.motionVectorFormat = motionFormat;
    resources.disocclusionConfidenceFormat = confidenceFormat;
    resources.halfResolutionLinearDepthFormat = depthFormat;
    resources.widthPixels = targetWidthPixels;
    resources.heightPixels = targetHeightPixels;
    resources.halfWidthPixels = halfWidthPixels;
    resources.halfHeightPixels = halfHeightPixels;
    return true;
}

} // namespace derivean::render::temporalAntialiasing::detail
