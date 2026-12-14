#pragma once

#include "frame-capture/schema/FrameIdentity.hpp"

#include <SDL3/SDL.h>
#include <memory>
#include <optional>
#include <utility>

namespace derivean::application {

// The image and its interface state are published together after submission.
// Only the render thread can replace or download the texture.
class PresentedFrame {
  public:
    PresentedFrame() = default;
    ~PresentedFrame();
    PresentedFrame(const PresentedFrame&) = delete;
    PresentedFrame& operator=(const PresentedFrame&) = delete;

    [[nodiscard]] SDL_GPUTexture* prepare(SDL_GPUDevice* device, SDL_GPUTextureFormat format, std::uint32_t width,
                                          std::uint32_t height);
    void present(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* destination, std::uint32_t width,
                 std::uint32_t height) const;

    void publish(FrameIdentity identity) {
        identity_ = std::move(identity);
    }

    void invalidate() {
        identity_.reset();
    }

    [[nodiscard]] const std::optional<FrameIdentity>& identity() const {
        return identity_;
    }

    using Surface = std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)>;
    [[nodiscard]] Surface download() const;

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTexture* texture_ = nullptr;
    std::uint32_t width_ = 0;
    std::uint32_t height_ = 0;
    SDL_PixelFormat pixelFormat_ = SDL_PIXELFORMAT_UNKNOWN;
    std::optional<FrameIdentity> identity_;
};

} // namespace derivean::application
