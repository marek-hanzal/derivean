// Cohesive GPU resource staging & upload utilities (287 lines): provides RAII-safe one-shot or borrowed-copy-pass
// upload helpers for 2D RGBA8/RGBA32F textures, 512-byte-aligned mipmapped 3D RGBA8 volume textures, and GPU buffers.
#include "device/fn/UploadDeviceResources.hpp"

#include <algorithm>
#include <array>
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

SDL_GPUTexture* uploadTexture3dRgba8Mipmapped(SDL_GPUDevice* gpuDevice,
                                              std::span<const std::span<const std::uint8_t>> mipLevelBytes,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              std::uint32_t depthPixels, SDL_GPUCopyPass* copies) noexcept {
    constexpr std::uint64_t maximumBytes = std::numeric_limits<std::uint32_t>::max();
    constexpr std::uint64_t placementAlignmentBytes = 512ULL;
    if (gpuDevice == nullptr || mipLevelBytes.empty() || widthPixels == 0U || heightPixels == 0U || depthPixels == 0U) {
        SDL_SetError("Invalid mipmapped 3D sampled texture upload");
        return nullptr;
    }

    std::uint32_t maximumValidMipLevels = 1U;
    std::uint32_t longestDimension = std::max({widthPixels, heightPixels, depthPixels});
    while (longestDimension > 1U) {
        longestDimension >>= 1U;
        ++maximumValidMipLevels;
    }
    std::array<std::uint32_t, 32U> mipStageOffsets{};
    if (mipLevelBytes.size() > maximumValidMipLevels || mipLevelBytes.size() > mipStageOffsets.size()) {
        SDL_SetError("Mipmapped 3D sampled texture mip count exceeds dimension limit");
        return nullptr;
    }

    constexpr std::uint64_t maximumTexels = maximumBytes / 4ULL;
    std::uint64_t totalStagedBytes = 0ULL;
    for (std::size_t mipLevel = 0U; mipLevel < mipLevelBytes.size(); ++mipLevel) {
        const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
        const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
        const std::uint32_t levelDepth = std::max(depthPixels >> mipLevel, 1U);
        if (static_cast<std::uint64_t>(levelWidth) > maximumTexels ||
            static_cast<std::uint64_t>(levelHeight) > maximumTexels / levelWidth ||
            static_cast<std::uint64_t>(levelDepth) > maximumTexels / levelWidth / levelHeight) {
            SDL_SetError("Mipmapped 3D sampled texture dimensions overflow GPU transfer limits");
            return nullptr;
        }
        const std::uint64_t expectedBytes = static_cast<std::uint64_t>(levelWidth) *
                                            static_cast<std::uint64_t>(levelHeight) *
                                            static_cast<std::uint64_t>(levelDepth) * 4ULL;
        if (mipLevelBytes[mipLevel].size() != expectedBytes || mipLevelBytes[mipLevel].data() == nullptr) {
            SDL_SetError("Mipmapped 3D sampled texture mip byte size does not match dimensions");
            return nullptr;
        }
        const std::uint64_t alignedOffset =
            (totalStagedBytes + placementAlignmentBytes - 1ULL) & ~(placementAlignmentBytes - 1ULL);
        if (alignedOffset > maximumBytes || expectedBytes > maximumBytes - alignedOffset) {
            SDL_SetError("Mipmapped 3D sampled texture byte size exceeds GPU transfer limits");
            return nullptr;
        }
        mipStageOffsets[mipLevel] = static_cast<std::uint32_t>(alignedOffset);
        totalStagedBytes = alignedOffset + expectedBytes;
    }

    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_3D;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = widthPixels;
    textureInformation.height = heightPixels;
    textureInformation.layer_count_or_depth = depthPixels;
    textureInformation.num_levels = static_cast<std::uint32_t>(mipLevelBytes.size());
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* textureHandle = SDL_CreateGPUTexture(gpuDevice, &textureInformation);
    if (textureHandle == nullptr) {
        return nullptr;
    }

    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        static_cast<std::uint32_t>(totalStagedBytes),
        0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (stagingBuffer == nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }

    auto* mappedBytes = static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, false));
    if (mappedBytes == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    for (std::size_t mipLevel = 0U; mipLevel < mipLevelBytes.size(); ++mipLevel) {
        std::memcpy(mappedBytes + mipStageOffsets[mipLevel], mipLevelBytes[mipLevel].data(),
                    mipLevelBytes[mipLevel].size());
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    const auto recordMipUploads = [&](SDL_GPUCopyPass* copyPass) noexcept {
        for (std::size_t mipLevel = 0U; mipLevel < mipLevelBytes.size(); ++mipLevel) {
            const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
            const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
            const std::uint32_t levelDepth = std::max(depthPixels >> mipLevel, 1U);
            SDL_GPUTextureTransferInfo transferSource{};
            transferSource.transfer_buffer = stagingBuffer;
            transferSource.offset = mipStageOffsets[mipLevel];
            transferSource.pixels_per_row = levelWidth;
            transferSource.rows_per_layer = levelHeight;
            SDL_GPUTextureRegion textureRegion{};
            textureRegion.texture = textureHandle;
            textureRegion.mip_level = static_cast<std::uint32_t>(mipLevel);
            textureRegion.w = levelWidth;
            textureRegion.h = levelHeight;
            textureRegion.d = levelDepth;
            SDL_UploadToGPUTexture(copyPass, &transferSource, &textureRegion, false);
        }
    };

    if (copies != nullptr) {
        recordMipUploads(copies);
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return textureHandle;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    recordMipUploads(copyPass);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    if (!submitted) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    return textureHandle;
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
