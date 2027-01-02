#include "device/service/OffscreenColorTarget.hpp"

#include "device/fn/ConvertHighDynamicRangeReadback.hpp"

#include <limits>

namespace derivean::render::device {

OffscreenColorTarget::~OffscreenColorTarget() {
    release();
}

void OffscreenColorTarget::release() noexcept {
    if (gpuDevice_ != nullptr) {
        if (downloadTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, downloadTransferBuffer_);
        }
        if (texture_ != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, texture_);
        }
    }
    downloadTransferBuffer_ = nullptr;
    downloadTransferBufferCapacityBytes_ = 0U;
    texture_ = nullptr;
    gpuDevice_ = nullptr;
    widthPixels_ = 0U;
    heightPixels_ = 0U;
    bytesPerPixel_ = 4U;
    textureFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    pixelFormat_ = SDL_PIXELFORMAT_UNKNOWN;
}

SDL_GPUTexture* OffscreenColorTarget::prepare(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels) {
    std::uint32_t targetBytesPerPixel = 0U;
    SDL_PixelFormat targetPixelFormat = SDL_PIXELFORMAT_UNKNOWN;
    switch (format) {
    case SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM:
        targetBytesPerPixel = 4U;
        targetPixelFormat = SDL_PIXELFORMAT_BGRA32;
        break;
    case SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM:
        targetBytesPerPixel = 4U;
        targetPixelFormat = SDL_PIXELFORMAT_RGBA32;
        break;
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
        targetBytesPerPixel = 8U;
        targetPixelFormat = SDL_PIXELFORMAT_UNKNOWN;
        break;
    case SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM:
        targetBytesPerPixel = 4U;
        targetPixelFormat = SDL_PIXELFORMAT_UNKNOWN;
        break;
    default:
        SDL_SetError("Expected an SDR BGRA/RGBA or HDR RGBA16F/R10G10B10A2 color target");
        return nullptr;
    }
    if (texture_ != nullptr && gpuDevice_ == gpuDevice && widthPixels_ == widthPixels &&
        heightPixels_ == heightPixels && textureFormat_ == format) {
        return texture_;
    }
    release();
    gpuDevice_ = gpuDevice;
    widthPixels_ = widthPixels;
    heightPixels_ = heightPixels;
    bytesPerPixel_ = targetBytesPerPixel;
    textureFormat_ = format;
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

OffscreenColorTarget::Surface OffscreenColorTarget::downloadRgb24(float paperWhiteLuminanceNits) const {
    Surface surface(nullptr, SDL_DestroySurface);
    // Align rows for D3D12 as well as Metal, including arbitrary window resizes.
    const auto rowPixels = (static_cast<std::uint64_t>(widthPixels_) + 63U) & ~std::uint64_t{63U};
    if (gpuDevice_ == nullptr || texture_ == nullptr || rowPixels == 0U || bytesPerPixel_ == 0U ||
        heightPixels_ > std::numeric_limits<std::uint32_t>::max() / (rowPixels * bytesPerPixel_)) {
        return surface;
    }
    const auto requiredTransferBytes = static_cast<std::uint32_t>(rowPixels * heightPixels_ * bytesPerPixel_);
    if (downloadTransferBuffer_ == nullptr || downloadTransferBufferCapacityBytes_ < requiredTransferBytes) {
        const SDL_GPUTransferBufferCreateInfo information{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = requiredTransferBytes,
            .props = 0,
        };
        SDL_GPUTransferBuffer* replacementTransfer = SDL_CreateGPUTransferBuffer(gpuDevice_, &information);
        if (replacementTransfer == nullptr) {
            return surface;
        }
        if (downloadTransferBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, downloadTransferBuffer_);
        }
        downloadTransferBuffer_ = replacementTransfer;
        downloadTransferBufferCapacityBytes_ = requiredTransferBytes;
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
    const SDL_GPUTextureTransferInfo destination{.transfer_buffer = downloadTransferBuffer_,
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
        if (auto* pixels = SDL_MapGPUTransferBuffer(gpuDevice_, downloadTransferBuffer_, false)) {
            if (textureFormat_ == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT) {
                surface = convertRgba16FloatBufferToRgb24Surface(pixels, widthPixels_, heightPixels_, rowPixels);
            } else if (textureFormat_ == SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM) {
                surface = convertHdr10PqBufferToRgb24Surface(pixels, widthPixels_, heightPixels_, rowPixels,
                                                             paperWhiteLuminanceNits);
            } else {
                const Surface mapped(SDL_CreateSurfaceFrom(static_cast<int>(widthPixels_),
                                                           static_cast<int>(heightPixels_), pixelFormat_, pixels,
                                                           static_cast<int>(rowPixels * bytesPerPixel_)),
                                     SDL_DestroySurface);
                if (mapped) {
                    surface.reset(SDL_ConvertSurface(mapped.get(), SDL_PIXELFORMAT_RGB24));
                }
            }
            SDL_UnmapGPUTransferBuffer(gpuDevice_, downloadTransferBuffer_);
        }
    }
    return surface;
}

} // namespace derivean::render::device
