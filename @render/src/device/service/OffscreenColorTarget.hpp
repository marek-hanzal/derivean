#pragma once

#include "device/fn/SwapchainColorSpaceNegotiation.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::render::device {

// RAII offscreen swapchain-compatible SDL_GPUTexture target (SDR BGRA/RGBA, Apple EDR RGBA16F, or HDR10 R10G10B10A2)
// with aligned sRGB RGB24 GPU readback.
class OffscreenColorTarget {
  public:
    using Surface = std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)>;

    OffscreenColorTarget() = default;
    ~OffscreenColorTarget();

    OffscreenColorTarget(const OffscreenColorTarget&) = delete;
    OffscreenColorTarget& operator=(const OffscreenColorTarget&) = delete;

    [[nodiscard]] SDL_GPUTexture* prepare(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                          std::uint32_t widthPixels, std::uint32_t heightPixels);
    void release() noexcept;

    [[nodiscard]] SDL_GPUTexture* textureHandle() const noexcept {
        return texture_;
    }

    [[nodiscard]] std::uint32_t widthPixels() const noexcept {
        return widthPixels_;
    }

    [[nodiscard]] std::uint32_t heightPixels() const noexcept {
        return heightPixels_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return texture_ != nullptr ? static_cast<std::size_t>(widthPixels_) * static_cast<std::size_t>(heightPixels_) *
                                         static_cast<std::size_t>(bytesPerPixel_)
                                   : 0U;
    }

    [[nodiscard]] SDL_GPUTextureFormat textureFormat() const noexcept {
        return textureFormat_;
    }

    [[nodiscard]] Surface downloadRgb24(float paperWhiteLuminanceNits = defaultReferenceSdrPaperWhiteNits) const;

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* texture_ = nullptr;
    mutable SDL_GPUTransferBuffer* downloadTransferBuffer_ = nullptr;
    mutable std::uint32_t downloadTransferBufferCapacityBytes_ = 0U;
    std::uint32_t widthPixels_ = 0U;
    std::uint32_t heightPixels_ = 0U;
    std::uint32_t bytesPerPixel_ = 4U;
    SDL_GPUTextureFormat textureFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_PixelFormat pixelFormat_ = SDL_PIXELFORMAT_UNKNOWN;
};

} // namespace derivean::render::device
