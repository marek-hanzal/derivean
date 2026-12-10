#include "device/fn/UploadDeviceResources.hpp"

#include <cstring>

namespace derivean::render::device {

namespace {

template <typename CopyCallback>
[[nodiscard]] bool submitOneShotStagingUpload(SDL_GPUDevice* gpuDevice, const void* sourceDataPointer,
                                              std::uint32_t byteCount, CopyCallback&& recordCopyPass) noexcept {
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

} // namespace

SDL_GPUBuffer* uploadInitializedStorageBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBufferUsageFlags usageFlags,
                                              const void* initialDataPointer, std::uint32_t byteCount) noexcept {
    if (gpuDevice == nullptr || byteCount == 0U) {
        return nullptr;
    }
    const SDL_GPUBufferCreateInfo bufferInformation{usageFlags, byteCount, 0U};
    SDL_GPUBuffer* gpuBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferInformation);
    if (gpuBuffer == nullptr || initialDataPointer == nullptr) {
        return gpuBuffer;
    }

    const bool uploaded =
        submitOneShotStagingUpload(gpuDevice, initialDataPointer, byteCount,
                                   [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* stagingBuffer) noexcept {
                                       const SDL_GPUTransferBufferLocation source{stagingBuffer, 0U};
                                       const SDL_GPUBufferRegion destination{gpuBuffer, 0U, byteCount};
                                       SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
                                   });
    if (!uploaded) {
        SDL_ReleaseGPUBuffer(gpuDevice, gpuBuffer);
        return nullptr;
    }
    return gpuBuffer;
}

SDL_GPUTexture* uploadTextureRgba8(SDL_GPUDevice* gpuDevice, const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                   std::uint32_t heightPixels) noexcept {
    if (gpuDevice == nullptr || pixelData == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }

    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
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

    const std::uint32_t byteCount = widthPixels * heightPixels * 4U;
    const bool uploaded = submitOneShotStagingUpload(
        gpuDevice, pixelData, byteCount, [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* stagingBuffer) noexcept {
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

} // namespace derivean::render::device
