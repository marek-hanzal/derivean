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

    void release(SDL_GPUDevice* device) noexcept {
        device::releaseTextureIfValid(device, colorCopyTexture);
        device::releaseTextureIfValid(device, depthCopyTexture);
        colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
        widthPixels = heightPixels = 0U;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (colorCopyTexture == nullptr || depthCopyTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
            return 0U;
        }
        const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
        return pixelCount * (4ULL + 8ULL);
    }
};

} // namespace derivean::render::gpuFluid
