#include "device/service/OffscreenColorTarget.hpp"

#include <limits>

namespace derivean::render::device {

OffscreenColorTarget::~OffscreenColorTarget() {
    release();
}

void OffscreenColorTarget::release() noexcept {
    if (texture_ != nullptr && gpuDevice_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, texture_);
    }
    texture_ = nullptr;
    gpuDevice_ = nullptr;
    widthPixels_ = 0U;
    heightPixels_ = 0U;
    pixelFormat_ = SDL_PIXELFORMAT_UNKNOWN;
}

SDL_GPUTexture* OffscreenColorTarget::prepare(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels) {
    if (format != SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM && format != SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM) {
        SDL_SetError("Expected an SDR BGRA or RGBA target");
        return nullptr;
    }
    const SDL_PixelFormat targetPixelFormat =
        format == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM ? SDL_PIXELFORMAT_BGRA32 : SDL_PIXELFORMAT_RGBA32;
    if (texture_ != nullptr && gpuDevice_ == gpuDevice && widthPixels_ == widthPixels &&
        heightPixels_ == heightPixels && pixelFormat_ == targetPixelFormat) {
        return texture_;
    }
    release();
    gpuDevice_ = gpuDevice;
    widthPixels_ = widthPixels;
    heightPixels_ = heightPixels;
    pixelFormat_ = targetPixelFormat;
    const SDL_GPUTextureCreateInfo information{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1,
        .num_levels = 1,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0,
    };
    texture_ = SDL_CreateGPUTexture(gpuDevice_, &information);
    return texture_;
}

OffscreenColorTarget::Surface OffscreenColorTarget::downloadRgb24() const {
    Surface surface(nullptr, SDL_DestroySurface);
    // Align rows for D3D12 as well as Metal, including arbitrary window resizes.
    const auto rowPixels = (static_cast<std::uint64_t>(widthPixels_) + 63U) & ~std::uint64_t{63U};
    if (gpuDevice_ == nullptr || texture_ == nullptr || rowPixels == 0U ||
        heightPixels_ > std::numeric_limits<std::uint32_t>::max() / (rowPixels * 4U)) {
        return surface;
    }
    const SDL_GPUTransferBufferCreateInfo information{.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                      .size =
                                                          static_cast<std::uint32_t>(rowPixels * heightPixels_ * 4U),
                                                      .props = 0};
    const auto releaseTransfer = [this](SDL_GPUTransferBuffer* transferBuffer) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, transferBuffer);
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseTransfer)> transfer(
        SDL_CreateGPUTransferBuffer(gpuDevice_, &information), releaseTransfer);
    if (!transfer) {
        return surface;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (commands == nullptr) {
        return surface;
    }
    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        return surface;
    }
    SDL_GPUTextureRegion source{};
    source.texture = texture_;
    source.w = widthPixels_;
    source.h = heightPixels_;
    source.d = 1;
    const SDL_GPUTextureTransferInfo destination{.transfer_buffer = transfer.get(),
                                                 .offset = 0,
                                                 .pixels_per_row = static_cast<std::uint32_t>(rowPixels),
                                                 .rows_per_layer = heightPixels_};
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence == nullptr) {
        return surface;
    }
    const bool ready = SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1);
    SDL_ReleaseGPUFence(gpuDevice_, fence);
    if (ready) {
        if (auto* pixels = SDL_MapGPUTransferBuffer(gpuDevice_, transfer.get(), false)) {
            const Surface mapped(SDL_CreateSurfaceFrom(static_cast<int>(widthPixels_), static_cast<int>(heightPixels_),
                                                       pixelFormat_, pixels, static_cast<int>(rowPixels * 4U)),
                                 SDL_DestroySurface);
            if (mapped) {
                surface.reset(SDL_ConvertSurface(mapped.get(), SDL_PIXELFORMAT_RGB24));
            }
            SDL_UnmapGPUTransferBuffer(gpuDevice_, transfer.get());
        }
    }
    return surface;
}

} // namespace derivean::render::device
