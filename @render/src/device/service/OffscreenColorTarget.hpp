#pragma once

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::render::device {

// RAII offscreen SDR BGRA/RGBA SDL_GPUTexture target with aligned RGB24 GPU readback.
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
        return texture_ != nullptr
                   ? static_cast<std::size_t>(widthPixels_) * static_cast<std::size_t>(heightPixels_) * 4ULL
                   : 0U;
    }

    [[nodiscard]] Surface downloadRgb24() const;

  private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTexture* texture_ = nullptr;
    std::uint32_t widthPixels_ = 0U;
    std::uint32_t heightPixels_ = 0U;
    SDL_PixelFormat pixelFormat_ = SDL_PIXELFORMAT_UNKNOWN;
};

} // namespace derivean::render::device
