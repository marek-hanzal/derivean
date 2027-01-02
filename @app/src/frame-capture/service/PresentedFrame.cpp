#include "frame-capture/service/PresentedFrame.hpp"

#include <cmath>

namespace derivean::application {

SDL_GPUTexture* PresentedFrame::prepare(SDL_GPUDevice* device, SDL_GPUTextureFormat format, std::uint32_t width,
                                        std::uint32_t height) {
    invalidate();
    return colorTarget_.prepare(device, format, width, height);
}

PresentedFrame::Presentation PresentedFrame::present(SDL_GPUCommandBuffer* commands, SDL_Window* window) const {
    if (!window && !acquire_) {
        return Presentation::complete;
    }
    const auto acquire = acquire_ ? acquire_ : SDL_WaitAndAcquireGPUSwapchainTexture;
    SDL_GPUTexture* destination = nullptr;
    std::uint32_t width = 0;
    std::uint32_t height = 0;
    if (!acquire(commands, window, &destination, &width, &height)) {
        return Presentation::failed;
    }
    if (!destination) {
        return Presentation::unavailable;
    }
    // An acquired image must be submitted even if a resize raced recording (SDL, docs/credits.md).
    SDL_GPUBlitInfo information{};
    information.source.texture = colorTarget_.textureHandle();
    information.source.w = colorTarget_.widthPixels();
    information.source.h = colorTarget_.heightPixels();
    information.destination.w = width;
    information.destination.h = height;
    information.destination.texture = destination;
    information.load_op = SDL_GPU_LOADOP_DONT_CARE;
    information.filter = SDL_GPU_FILTER_NEAREST;
    SDL_BlitGPUTexture(commands, &information);
    return width == colorTarget_.widthPixels() && height == colorTarget_.heightPixels() ? Presentation::complete
                                                                                        : Presentation::stretched;
}

PresentedFrame::Surface PresentedFrame::download(float paperWhiteLuminanceNitsOverride) const {
    if (!identity_) {
        return Surface(nullptr, SDL_DestroySurface);
    }
    const float effectivePaperWhiteNits =
        (std::isfinite(paperWhiteLuminanceNitsOverride) && paperWhiteLuminanceNitsOverride > 0.0f)
            ? paperWhiteLuminanceNitsOverride
            : identity_->paperWhiteLuminanceNits;
    return colorTarget_.downloadRgb24(effectivePaperWhiteNits);
}

} // namespace derivean::application
