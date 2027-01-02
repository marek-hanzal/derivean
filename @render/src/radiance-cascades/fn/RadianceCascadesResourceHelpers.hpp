#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "radiance-cascades/fn/RadianceCascadesLayoutHelpers.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::radianceCascades::detail {

struct RadianceCascadesBackingTextures {
    SDL_GPUTexture* sceneRadiancePyramidTexture = nullptr;
    SDL_GPUTexture* sceneDepthMaxPyramidTexture = nullptr;
    SDL_GPUTexture* cascadeAtlasPingTexture = nullptr;
    SDL_GPUTexture* cascadeAtlasPongTexture = nullptr;
    SDL_GPUTexture* resolvedIrradianceTexture = nullptr;
    RadianceCascadesBackingLayout layout{};
    bool ownsSceneRadiancePyramidTexture = false;

    [[nodiscard]] bool isAllocatedFor(std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
                                      SDL_GPUTexture* externalSceneRadiancePyramidTexture = nullptr) const noexcept {
        const bool radiancePyramidMatches =
            externalSceneRadiancePyramidTexture != nullptr
                ? (!ownsSceneRadiancePyramidTexture &&
                   sceneRadiancePyramidTexture == externalSceneRadiancePyramidTexture)
                : (ownsSceneRadiancePyramidTexture && sceneRadiancePyramidTexture != nullptr);
        return radiancePyramidMatches && sceneDepthMaxPyramidTexture != nullptr && cascadeAtlasPingTexture != nullptr &&
               cascadeAtlasPongTexture != nullptr && resolvedIrradianceTexture != nullptr &&
               layout.backingWidthPixels == backingWidthPixels && layout.backingHeightPixels == backingHeightPixels;
    }
};

struct RadianceCascadesFallbackTextures {
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d = nullptr;
    SDL_GPUTexture* fallbackClipmapTexture2dArray = nullptr;
    bool initialized = false;
    bool pendingInitialization = false;
};

inline void releaseBackingTextures(SDL_GPUDevice* device, RadianceCascadesBackingTextures& resources) noexcept {
    if (resources.ownsSceneRadiancePyramidTexture) {
        device::releaseTextureIfValid(device, resources.sceneRadiancePyramidTexture);
    } else {
        resources.sceneRadiancePyramidTexture = nullptr;
    }
    resources.ownsSceneRadiancePyramidTexture = false;
    device::releaseTextureIfValid(device, resources.sceneDepthMaxPyramidTexture);
    device::releaseTextureIfValid(device, resources.cascadeAtlasPingTexture);
    device::releaseTextureIfValid(device, resources.cascadeAtlasPongTexture);
    device::releaseTextureIfValid(device, resources.resolvedIrradianceTexture);
    resources.layout = {};
}

[[nodiscard]] inline bool ensureBackingTexturesAllocated(
    SDL_GPUDevice* device, std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
    RadianceCascadesBackingTextures& resources, std::uint32_t& allocationCountInOut,
    SDL_GPUTexture* externalSceneRadiancePyramidTexture = nullptr) noexcept {
    if (device == nullptr || backingWidthPixels == 0U || backingHeightPixels == 0U) {
        return false;
    }
    if (resources.isAllocatedFor(backingWidthPixels, backingHeightPixels, externalSceneRadiancePyramidTexture)) {
        return true;
    }

    const RadianceCascadesBackingLayout layout =
        computeRadianceCascadesBackingLayout(backingWidthPixels, backingHeightPixels);
    constexpr SDL_GPUTextureUsageFlags computeSampledUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;

    const bool ownedSubtargetsMatch =
        resources.sceneDepthMaxPyramidTexture != nullptr && resources.cascadeAtlasPingTexture != nullptr &&
        resources.cascadeAtlasPongTexture != nullptr && resources.resolvedIrradianceTexture != nullptr &&
        resources.layout.backingWidthPixels == backingWidthPixels &&
        resources.layout.backingHeightPixels == backingHeightPixels;

    if (!ownedSubtargetsMatch) {
        releaseBackingTextures(device, resources);
        resources.sceneDepthMaxPyramidTexture =
            device::createTexture2d(device, layout.sceneProxyWidthPixels, layout.sceneProxyHeightPixels,
                                    radianceDepthPyramidTextureFormat, computeSampledUsage, radianceSceneProxyMipCount);
        resources.cascadeAtlasPingTexture =
            device::createTexture2d(device, layout.cascadeAtlasWidthPixels, layout.cascadeAtlasHeightPixels,
                                    radianceColorTextureFormat, computeSampledUsage, 1U);
        resources.cascadeAtlasPongTexture =
            device::createTexture2d(device, layout.cascadeAtlasWidthPixels, layout.cascadeAtlasHeightPixels,
                                    radianceColorTextureFormat, computeSampledUsage, 1U);
        resources.resolvedIrradianceTexture =
            device::createTexture2d(device, layout.resolveWidthPixels, layout.resolveHeightPixels,
                                    radianceColorTextureFormat, computeSampledUsage, 1U);
        if (resources.sceneDepthMaxPyramidTexture == nullptr || resources.cascadeAtlasPingTexture == nullptr ||
            resources.cascadeAtlasPongTexture == nullptr || resources.resolvedIrradianceTexture == nullptr) {
            releaseBackingTextures(device, resources);
            return false;
        }
        resources.layout = layout;
        ++allocationCountInOut;
    }

    if (externalSceneRadiancePyramidTexture != nullptr) {
        if (resources.ownsSceneRadiancePyramidTexture) {
            device::releaseTextureIfValid(device, resources.sceneRadiancePyramidTexture);
        }
        resources.sceneRadiancePyramidTexture = externalSceneRadiancePyramidTexture;
        resources.ownsSceneRadiancePyramidTexture = false;
    } else if (!resources.ownsSceneRadiancePyramidTexture || resources.sceneRadiancePyramidTexture == nullptr) {
        resources.sceneRadiancePyramidTexture =
            device::createTexture2d(device, layout.sceneProxyWidthPixels, layout.sceneProxyHeightPixels,
                                    radianceColorTextureFormat, computeSampledUsage, radianceSceneProxyMipCount);
        resources.ownsSceneRadiancePyramidTexture = resources.sceneRadiancePyramidTexture != nullptr;
        if (resources.sceneRadiancePyramidTexture == nullptr) {
            releaseBackingTextures(device, resources);
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool createFallbackTextures(SDL_GPUDevice* device,
                                                 RadianceCascadesFallbackTextures& fallbacks) noexcept {
    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbacks.fallbackColorTexture2d =
        device::createTexture2d(device, 1U, 1U, radianceColorTextureFormat, fallbackUsage);
    fallbacks.fallbackDepthTexture2d =
        device::createTexture2d(device, 1U, 1U, radianceDepthPyramidTextureFormat, fallbackUsage);
    fallbacks.fallbackClipmapTexture2dArray = device::createFallbackTexture2dArray(device, radianceColorTextureFormat);
    fallbacks.initialized = false;
    fallbacks.pendingInitialization = false;
    return fallbacks.fallbackColorTexture2d != nullptr && fallbacks.fallbackDepthTexture2d != nullptr &&
           fallbacks.fallbackClipmapTexture2dArray != nullptr;
}

inline void releaseFallbackTextures(SDL_GPUDevice* device, RadianceCascadesFallbackTextures& fallbacks) noexcept {
    device::releaseTextureIfValid(device, fallbacks.fallbackColorTexture2d);
    device::releaseTextureIfValid(device, fallbacks.fallbackDepthTexture2d);
    device::releaseTextureIfValid(device, fallbacks.fallbackClipmapTexture2dArray);
    fallbacks.initialized = false;
    fallbacks.pendingInitialization = false;
}

[[nodiscard]] inline bool ensureFallbackTexturesInitialized(SDL_GPUCommandBuffer* commandBuffer,
                                                            RadianceCascadesFallbackTextures& fallbacks) noexcept {
    if (fallbacks.initialized || fallbacks.pendingInitialization) {
        return true;
    }
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbacks.fallbackColorTexture2d, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbacks.fallbackDepthTexture2d, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, fallbacks.fallbackClipmapTexture2dArray, 0.0f)) {
        return false;
    }
    fallbacks.pendingInitialization = true;
    return true;
}

} // namespace derivean::render::radianceCascades::detail
