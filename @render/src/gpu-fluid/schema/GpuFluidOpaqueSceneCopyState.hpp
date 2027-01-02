#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render::gpuFluid {

struct GpuFluidOpaqueSceneCopyState {
    SDL_GPUTexture* colorCopyTexture = nullptr;
    SDL_GPUTexture* depthCopyTexture = nullptr;
    SDL_GPUTextureFormat colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    bool ownsColorCopyTexture = false;

    void release(SDL_GPUDevice* device) noexcept {
        if (ownsColorCopyTexture) {
            device::releaseTextureIfValid(device, colorCopyTexture);
        } else {
            colorCopyTexture = nullptr;
        }
        ownsColorCopyTexture = false;
        device::releaseTextureIfValid(device, depthCopyTexture);
        colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
        widthPixels = heightPixels = 0U;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (depthCopyTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
            return 0U;
        }
        const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
        const std::size_t colorCopyBytes =
            (ownsColorCopyTexture && colorCopyTexture != nullptr) ? (pixelCount * 8ULL) : 0ULL;
        // R32G32_FLOAT stores 8 bytes per texel (minDepth, maxDepth).
        const std::size_t depthCopyBytes = pixelCount * 8ULL;
        return colorCopyBytes + depthCopyBytes;
    }
};

} // namespace derivean::render::gpuFluid
