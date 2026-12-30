#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "sdf-global-illumination/schema/SdfGlobalIlluminationResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdint>

namespace derivean::render::sdfGlobalIllumination::detail {

struct SdfGlobalIlluminationFallbackTextures {
    SDL_GPUTexture* neutralRadianceTexture2d = nullptr;
    SDL_GPUTexture* clipmapTexture2dArray = nullptr;
    SDL_GPUTexture* guideTexture2d = nullptr;
    bool initialized = false;
    bool pendingInitialization = false;

    [[nodiscard]] bool create(SDL_GPUDevice* device) noexcept {
        if (device == nullptr) {
            return false;
        }
        constexpr SDL_GPUTextureUsageFlags samplerTargetUsage =
            SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        neutralRadianceTexture2d =
            device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, samplerTargetUsage);
        clipmapTexture2dArray = device::createFallbackTexture2dArray(device, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);
        guideTexture2d = device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_UINT,
                                                 SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ);
        initialized = false;
        pendingInitialization = false;
        return neutralRadianceTexture2d != nullptr && clipmapTexture2dArray != nullptr && guideTexture2d != nullptr;
    }

    [[nodiscard]] bool initializeOnce(SDL_GPUCommandBuffer* commandBuffer) noexcept {
        if (initialized || pendingInitialization) {
            return true;
        }
        if (!device::clearSinglePixelFallbackTexture(commandBuffer, neutralRadianceTexture2d, 0.0f) ||
            !device::clearSinglePixelFallbackTexture(commandBuffer, clipmapTexture2dArray, 0.0f)) {
            return false;
        }
        pendingInitialization = true;
        return true;
    }

    void commitInitialization(bool wasSubmitted) noexcept {
        if (wasSubmitted && pendingInitialization) {
            initialized = true;
        }
        pendingInitialization = false;
    }

    void release(SDL_GPUDevice* device) noexcept {
        device::releaseTextureIfValid(device, neutralRadianceTexture2d);
        device::releaseTextureIfValid(device, clipmapTexture2dArray);
        device::releaseTextureIfValid(device, guideTexture2d);
        initialized = false;
        pendingInitialization = false;
    }
};

inline void releaseSdfGlobalIlluminationResources(SDL_GPUDevice* device,
                                                  SdfGlobalIlluminationResources& resources) noexcept {
    if (device != nullptr) {
        device::releaseTextureIfValid(device, resources.rawRadianceAndSkyTexture);
        for (SDL_GPUTexture*& texture : resources.historyRadianceTextures) {
            device::releaseTextureIfValid(device, texture);
        }
        for (SDL_GPUTexture*& texture : resources.guideNormalAndDepthTextures) {
            device::releaseTextureIfValid(device, texture);
        }
    }
    resources = {};
}

[[nodiscard]] inline bool ensureSdfGlobalIlluminationResourcesAllocated(
    SDL_GPUDevice* device, std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    SdfGlobalIlluminationResources& resources) noexcept {
    if (device == nullptr || targetWidthPixels == 0U || targetHeightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(targetWidthPixels, targetHeightPixels)) {
        return true;
    }
    releaseSdfGlobalIlluminationResources(device, resources);

    const std::uint32_t halfWidthPixels = std::max(1U, (targetWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (targetHeightPixels + 1U) / 2U);
    constexpr SDL_GPUTextureUsageFlags radianceUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags guideUsage =
        SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureFormat radianceFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
    constexpr SDL_GPUTextureFormat guideFormat = SDL_GPU_TEXTUREFORMAT_R32_UINT;

    resources.rawRadianceAndSkyTexture =
        device::createTexture2d(device, halfWidthPixels, halfHeightPixels, radianceFormat, radianceUsage);
    resources.historyRadianceTextures[0U] =
        device::createTexture2d(device, halfWidthPixels, halfHeightPixels, radianceFormat, radianceUsage);
    resources.historyRadianceTextures[1U] =
        device::createTexture2d(device, halfWidthPixels, halfHeightPixels, radianceFormat, radianceUsage);
    resources.guideNormalAndDepthTextures[0U] =
        device::createTexture2d(device, halfWidthPixels, halfHeightPixels, guideFormat, guideUsage);
    resources.guideNormalAndDepthTextures[1U] =
        device::createTexture2d(device, halfWidthPixels, halfHeightPixels, guideFormat, guideUsage);

    if (resources.rawRadianceAndSkyTexture == nullptr || resources.historyRadianceTextures[0U] == nullptr ||
        resources.historyRadianceTextures[1U] == nullptr || resources.guideNormalAndDepthTextures[0U] == nullptr ||
        resources.guideNormalAndDepthTextures[1U] == nullptr) {
        releaseSdfGlobalIlluminationResources(device, resources);
        return false;
    }

    resources.radianceFormat = radianceFormat;
    resources.guideFormat = guideFormat;
    resources.targetWidthPixels = targetWidthPixels;
    resources.targetHeightPixels = targetHeightPixels;
    resources.halfWidthPixels = halfWidthPixels;
    resources.halfHeightPixels = halfHeightPixels;
    return true;
}

} // namespace derivean::render::sdfGlobalIllumination::detail
