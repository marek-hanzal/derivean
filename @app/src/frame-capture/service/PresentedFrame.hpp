#pragma once

#include "device/service/OffscreenColorTarget.hpp"
#include "frame-capture/schema/FrameIdentity.hpp"

#include <SDL3/SDL.h>
#include <cstddef>
#include <optional>
#include <utility>

namespace derivean::application {

// The image and its interface state are published together after submission.
// Only the render thread can replace or download the texture.
class PresentedFrame {
  public:
    using AcquireTarget = decltype(&SDL_WaitAndAcquireGPUSwapchainTexture);
    using Surface = render::device::OffscreenColorTarget::Surface;
    enum class Presentation { complete, stretched, unavailable, failed };

    PresentedFrame() = default;

    explicit PresentedFrame(AcquireTarget acquire) : acquire_(acquire) {
    }

    ~PresentedFrame() = default;
    PresentedFrame(const PresentedFrame&) = delete;
    PresentedFrame& operator=(const PresentedFrame&) = delete;

    [[nodiscard]] SDL_GPUTexture* prepare(SDL_GPUDevice* device, SDL_GPUTextureFormat format, std::uint32_t width,
                                          std::uint32_t height);
    [[nodiscard]] Presentation present(SDL_GPUCommandBuffer* commands, SDL_Window* window) const;

    std::optional<FrameIdentity> publish(FrameIdentity identity) {
        std::optional<FrameIdentity> previous = std::move(identity_);
        identity_ = std::move(identity);
        return previous;
    }

    std::optional<FrameIdentity> invalidate() {
        std::optional<FrameIdentity> previous = std::move(identity_);
        identity_.reset();
        return previous;
    }

    [[nodiscard]] const std::optional<FrameIdentity>& identity() const {
        return identity_;
    }

    [[nodiscard]] Surface download(float paperWhiteLuminanceNitsOverride = 0.0f) const;

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return colorTarget_.allocatedGpuBytes();
    }

  private:
    AcquireTarget acquire_ = nullptr;
    render::device::OffscreenColorTarget colorTarget_{};
    std::optional<FrameIdentity> identity_;
};

} // namespace derivean::application
