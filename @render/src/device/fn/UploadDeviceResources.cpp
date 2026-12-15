#include "device/fn/UploadDeviceResources.hpp"

#include <cstring>
#include <limits>

namespace derivean::render::device {

namespace {

template <typename CopyCallback>
[[nodiscard]] bool stageUpload(SDL_GPUDevice* gpuDevice, const void* sourceDataPointer, std::uint32_t byteCount,
                               SDL_GPUCopyPass* copies, CopyCallback&& recordCopyPass) noexcept {
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (stagingBuffer == nullptr) {
        return false;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    if (copies) {
        recordCopyPass(copies, stagingBuffer);
        // SDL retains the recorded transfer until the command buffer completes or is cancelled.
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return true;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }

    recordCopyPass(copyPass, stagingBuffer);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    return submitted;
}

SDL_GPUTexture* uploadSampledTexture(SDL_GPUDevice* gpuDevice, const void* pixelData, std::uint32_t widthPixels,
                                     std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                     std::uint32_t bytesPerPixel, SDL_GPUCopyPass* copies) noexcept {
    constexpr auto maximumBytes = std::numeric_limits<std::uint32_t>::max();
    if (gpuDevice == nullptr || pixelData == nullptr || widthPixels == 0 || heightPixels == 0 ||
        widthPixels > maximumBytes / bytesPerPixel / heightPixels) {
        SDL_SetError("Invalid sampled texture upload");
        return nullptr;
    }

    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D;
    textureInformation.format = format;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = widthPixels;
    textureInformation.height = heightPixels;
    textureInformation.layer_count_or_depth = 1U;
    textureInformation.num_levels = 1U;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* textureHandle = SDL_CreateGPUTexture(gpuDevice, &textureInformation);
    if (textureHandle == nullptr) {
        return nullptr;
    }

    const std::uint32_t byteCount = widthPixels * heightPixels * bytesPerPixel;
    const bool uploaded = stageUpload(gpuDevice, pixelData, byteCount, copies,
                                      [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* stagingBuffer) noexcept {
                                          SDL_GPUTextureTransferInfo transferSource{};
                                          transferSource.transfer_buffer = stagingBuffer;
                                          transferSource.pixels_per_row = widthPixels;
                                          transferSource.rows_per_layer = heightPixels;
                                          SDL_GPUTextureRegion textureRegion{};
                                          textureRegion.texture = textureHandle;
                                          textureRegion.w = widthPixels;
                                          textureRegion.h = heightPixels;
                                          textureRegion.d = 1U;
                                          SDL_UploadToGPUTexture(copyPass, &transferSource, &textureRegion, false);
                                      });
    if (!uploaded) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    return textureHandle;
}

} // namespace

SDL_GPUTexture* uploadTextureRgba8(SDL_GPUDevice* gpuDevice, const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                   std::uint32_t heightPixels) noexcept {
    return uploadSampledTexture(gpuDevice, pixelData, widthPixels, heightPixels, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                4, nullptr);
}

SDL_GPUTexture* uploadFourChannelFloatTexture(SDL_GPUDevice* gpuDevice, std::span<const float> channels,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              SDL_GPUCopyPass* copies) noexcept {
    const auto pixelCount = static_cast<std::uint64_t>(widthPixels) * heightPixels;
    if (channels.size() % 4 || channels.size() / 4 != pixelCount) {
        SDL_SetError("Four-channel float texture dimensions differ from its pixel data");
        return nullptr;
    }
    return uploadSampledTexture(gpuDevice, channels.data(), widthPixels, heightPixels,
                                SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT, 4 * sizeof(float), copies);
}

SDL_GPUBuffer* uploadGpuBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBufferUsageFlags usage,
                               std::span<const std::byte> bytes, SDL_GPUCopyPass* copies) noexcept {
    if (gpuDevice == nullptr || bytes.empty() || bytes.size() > std::numeric_limits<std::uint32_t>::max()) {
        SDL_SetError("Invalid GPU buffer upload");
        return nullptr;
    }
    const auto size = static_cast<std::uint32_t>(bytes.size());
    const SDL_GPUBufferCreateInfo allocation{usage, size, 0};
    auto* buffer = SDL_CreateGPUBuffer(gpuDevice, &allocation);
    if (!buffer) {
        return nullptr;
    }
    if (!stageUpload(gpuDevice, bytes.data(), size, copies,
                     [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) {
                         const SDL_GPUTransferBufferLocation source{transferBuffer, 0};
                         const SDL_GPUBufferRegion region{buffer, 0, size};
                         SDL_UploadToGPUBuffer(copyPass, &source, &region, false);
                     })) {
        SDL_ReleaseGPUBuffer(gpuDevice, buffer);
        return nullptr;
    }
    return buffer;
}

SDL_GPUBuffer* uploadVertexBuffer(SDL_GPUDevice* gpuDevice, std::span<const std::byte> bytes,
                                  SDL_GPUCopyPass* copies) noexcept {
    return uploadGpuBuffer(gpuDevice, SDL_GPU_BUFFERUSAGE_VERTEX, bytes, copies);
}

} // namespace derivean::render::device
