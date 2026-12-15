#include "frame-capture/service/PresentedFrame.hpp"

#include <limits>

namespace derivean::application {

PresentedFrame::~PresentedFrame() {
    if (texture_) {
        SDL_ReleaseGPUTexture(device_, texture_);
    }
}

SDL_GPUTexture* PresentedFrame::prepare(SDL_GPUDevice* device, SDL_GPUTextureFormat format, std::uint32_t width,
                                        std::uint32_t height) {
    invalidate();
    if (texture_ && width_ == width && height_ == height) {
        return texture_;
    }
    if (format != SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM && format != SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM) {
        SDL_SetError("Expected an SDR BGRA or RGBA target");
        return nullptr;
    }
    if (texture_) {
        SDL_ReleaseGPUTexture(device_, texture_);
    }
    device_ = device;
    width_ = width;
    height_ = height;
    pixelFormat_ = format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ? SDL_PIXELFORMAT_BGRA32 : SDL_PIXELFORMAT_RGBA32;
    const SDL_GPUTextureCreateInfo information{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = width,
        .height = height,
        .layer_count_or_depth = 1,
        .num_levels = 1,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0,
    };
    texture_ = SDL_CreateGPUTexture(device_, &information);
    return texture_;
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
    information.source.texture = texture_;
    information.source.w = width_;
    information.source.h = height_;
    information.destination.w = width;
    information.destination.h = height;
    information.destination.texture = destination;
    information.load_op = SDL_GPU_LOADOP_DONT_CARE;
    information.filter = SDL_GPU_FILTER_NEAREST;
    SDL_BlitGPUTexture(commands, &information);
    return width == width_ && height == height_ ? Presentation::complete : Presentation::stretched;
}

PresentedFrame::Surface PresentedFrame::download() const {
    Surface surface(nullptr, SDL_DestroySurface);
    // Align rows for D3D12 as well as Metal, including arbitrary window resizes.
    const auto rowPixels = (static_cast<std::uint64_t>(width_) + 63) & ~std::uint64_t{63};
    if (!identity_ || rowPixels == 0 || height_ > std::numeric_limits<std::uint32_t>::max() / (rowPixels * 4)) {
        return surface;
    }
    const SDL_GPUTransferBufferCreateInfo information{.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                      .size = static_cast<std::uint32_t>(rowPixels * height_ * 4),
                                                      .props = 0};
    const auto release = [this](SDL_GPUTransferBuffer* buffer) {
        SDL_ReleaseGPUTransferBuffer(device_, buffer);
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(release)> transfer(
        SDL_CreateGPUTransferBuffer(device_, &information), release);
    if (!transfer) {
        return surface;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(device_);
    if (!commands) {
        return surface;
    }
    auto* pass = SDL_BeginGPUCopyPass(commands);
    if (!pass) {
        SDL_CancelGPUCommandBuffer(commands);
        return surface;
    }
    SDL_GPUTextureRegion source{};
    source.texture = texture_;
    source.w = width_;
    source.h = height_;
    source.d = 1;
    const SDL_GPUTextureTransferInfo destination{.transfer_buffer = transfer.get(),
                                                 .offset = 0,
                                                 .pixels_per_row = static_cast<std::uint32_t>(rowPixels),
                                                 .rows_per_layer = height_};
    SDL_DownloadFromGPUTexture(pass, &source, &destination);
    SDL_EndGPUCopyPass(pass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (!fence) {
        return surface;
    }
    const bool ready = SDL_WaitForGPUFences(device_, true, &fence, 1);
    SDL_ReleaseGPUFence(device_, fence);
    if (ready) {
        if (auto* pixels = SDL_MapGPUTransferBuffer(device_, transfer.get(), false)) {
            const Surface mapped(SDL_CreateSurfaceFrom(static_cast<int>(width_), static_cast<int>(height_),
                                                       pixelFormat_, pixels, static_cast<int>(rowPixels * 4)),
                                 SDL_DestroySurface);
            if (mapped) {
                surface.reset(SDL_ConvertSurface(mapped.get(), SDL_PIXELFORMAT_RGB24));
            }
            SDL_UnmapGPUTransferBuffer(device_, transfer.get());
        }
    }
    return surface;
}

} // namespace derivean::application
