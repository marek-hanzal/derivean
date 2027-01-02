// Cohesive GPU texture upload helpers (274 lines): routes 2D RGBA8, 4-channel float, and 3D mipmapped volume texture
// uploads through UnifiedMemoryUploadRing with 512-byte placement alignment and staged fallback for unregistered
// devices.
#include "device/fn/UploadDeviceResources.hpp"

#include "device/fn/StageDeviceUpload.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <limits>

namespace derivean::render::device {
namespace {

[[nodiscard]] bool submitUnifiedBatch(SDL_GPUDevice* gpuDevice, unifiedMemory::UnifiedMemoryUploadRing& uploadRing,
                                      unifiedMemory::UnifiedMemoryUploadBatch& batch,
                                      SDL_GPUCopyPass* copies) noexcept {
    if (copies != nullptr) {
        return batch.flushIntoCopyPass(copies);
    }
    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        batch.abort();
        return false;
    }
    if (!batch.flush(commandBuffer)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    if (submitted) {
        uploadRing.markActiveSlotSubmittedWithoutFence();
    }
    return submitted;
}

SDL_GPUTexture* uploadSampledTexture(SDL_GPUDevice* gpuDevice, const void* pixelData, std::uint32_t widthPixels,
                                     std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                     std::uint32_t bytesPerPixel, SDL_GPUCopyPass* copies) noexcept {
    constexpr auto maximumBytes = std::numeric_limits<std::uint32_t>::max();
    if (gpuDevice == nullptr || pixelData == nullptr || widthPixels == 0U || heightPixels == 0U ||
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
    bool uploaded = false;
    if (auto* const uploadRing = unifiedMemory::findUnifiedMemoryUploadRingForDevice(gpuDevice);
        uploadRing != nullptr) {
        unifiedMemory::UnifiedMemoryUploadBatch batch = uploadRing->beginBatch();
        if (void* const writePointer =
                batch.reserveTextureUpload(textureHandle, widthPixels, heightPixels, 1U, byteCount);
            writePointer != nullptr) {
            std::memcpy(writePointer, pixelData, byteCount);
            uploaded = submitUnifiedBatch(gpuDevice, *uploadRing, batch, copies);
        }
    }
    if (!uploaded) {
        uploaded = stageDeviceUpload(gpuDevice, pixelData, byteCount, copies,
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
    }
    if (!uploaded) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    return textureHandle;
}

[[nodiscard]] bool computeMipmappedVolumeStagingLayout(std::span<const std::span<const std::uint8_t>> mipLevelBytes,
                                                       std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                       std::uint32_t depthPixels,
                                                       std::array<std::uint32_t, 32U>& mipStageOffsetsOut,
                                                       std::uint32_t& totalStagedBytesOut) noexcept {
    constexpr std::uint64_t maximumBytes = std::numeric_limits<std::uint32_t>::max();
    constexpr std::uint64_t placementAlignmentBytes = 512ULL;

    std::uint32_t maximumValidMipLevels = 1U;
    std::uint32_t longestDimension = std::max({widthPixels, heightPixels, depthPixels});
    while (longestDimension > 1U) {
        longestDimension >>= 1U;
        ++maximumValidMipLevels;
    }
    if (mipLevelBytes.size() > maximumValidMipLevels || mipLevelBytes.size() > mipStageOffsetsOut.size()) {
        SDL_SetError("Mipmapped 3D sampled texture mip count exceeds dimension limit");
        return false;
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
            return false;
        }
        const std::uint64_t expectedBytes = static_cast<std::uint64_t>(levelWidth) *
                                            static_cast<std::uint64_t>(levelHeight) *
                                            static_cast<std::uint64_t>(levelDepth) * 4ULL;
        if (mipLevelBytes[mipLevel].size() != expectedBytes || mipLevelBytes[mipLevel].data() == nullptr) {
            SDL_SetError("Mipmapped 3D sampled texture mip byte size does not match dimensions");
            return false;
        }
        const std::uint64_t alignedOffset =
            (totalStagedBytes + placementAlignmentBytes - 1ULL) & ~(placementAlignmentBytes - 1ULL);
        if (alignedOffset > maximumBytes || expectedBytes > maximumBytes - alignedOffset) {
            SDL_SetError("Mipmapped 3D sampled texture byte size exceeds GPU transfer limits");
            return false;
        }
        mipStageOffsetsOut[mipLevel] = static_cast<std::uint32_t>(alignedOffset);
        totalStagedBytes = alignedOffset + expectedBytes;
    }
    totalStagedBytesOut = static_cast<std::uint32_t>(totalStagedBytes);
    return true;
}

} // namespace

SDL_GPUTexture* uploadTextureRgba8(SDL_GPUDevice* gpuDevice, const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                   std::uint32_t heightPixels) noexcept {
    return uploadSampledTexture(gpuDevice, pixelData, widthPixels, heightPixels, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                4U, nullptr);
}

SDL_GPUTexture* uploadTexture3dRgba8Mipmapped(SDL_GPUDevice* gpuDevice,
                                              std::span<const std::span<const std::uint8_t>> mipLevelBytes,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              std::uint32_t depthPixels, SDL_GPUCopyPass* copies) noexcept {
    if (gpuDevice == nullptr || mipLevelBytes.empty() || widthPixels == 0U || heightPixels == 0U || depthPixels == 0U) {
        SDL_SetError("Invalid mipmapped 3D sampled texture upload");
        return nullptr;
    }

    std::array<std::uint32_t, 32U> mipStageOffsets{};
    std::uint32_t totalStagedBytes = 0U;
    if (!computeMipmappedVolumeStagingLayout(mipLevelBytes, widthPixels, heightPixels, depthPixels, mipStageOffsets,
                                             totalStagedBytes)) {
        return nullptr;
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

    bool uploaded = false;
    if (auto* const uploadRing = unifiedMemory::findUnifiedMemoryUploadRingForDevice(gpuDevice);
        uploadRing != nullptr) {
        unifiedMemory::UnifiedMemoryUploadBatch batch = uploadRing->beginBatch();
        bool allLevelsReserved = batch.isActive();
        for (std::size_t mipLevel = 0U; allLevelsReserved && mipLevel < mipLevelBytes.size(); ++mipLevel) {
            const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
            const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
            const std::uint32_t levelDepth = std::max(depthPixels >> mipLevel, 1U);
            const auto levelByteCount = static_cast<std::uint32_t>(mipLevelBytes[mipLevel].size());
            void* const writePointer =
                batch.reserveTextureUpload(textureHandle, levelWidth, levelHeight, levelDepth, levelByteCount,
                                           static_cast<std::uint32_t>(mipLevel), 0U, levelWidth, levelHeight, false);
            if (writePointer == nullptr) {
                allLevelsReserved = false;
                break;
            }
            std::memcpy(writePointer, mipLevelBytes[mipLevel].data(), levelByteCount);
        }
        if (allLevelsReserved) {
            uploaded = submitUnifiedBatch(gpuDevice, *uploadRing, batch, copies);
        } else {
            batch.abort();
        }
    }

    if (!uploaded) {
        const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, totalStagedBytes,
                                                                  0U};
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
        uploaded =
            submitStagedCopyPass(gpuDevice, stagingBuffer, copies,
                                 [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) noexcept {
                                     for (std::size_t mipLevel = 0U; mipLevel < mipLevelBytes.size(); ++mipLevel) {
                                         const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
                                         const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
                                         const std::uint32_t levelDepth = std::max(depthPixels >> mipLevel, 1U);
                                         SDL_GPUTextureTransferInfo transferSource{};
                                         transferSource.transfer_buffer = transferBuffer;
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
                                 });
    }
    if (!uploaded) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    return textureHandle;
}

SDL_GPUTexture* uploadFourChannelFloatTexture(SDL_GPUDevice* gpuDevice, std::span<const float> channels,
                                              std::uint32_t widthPixels, std::uint32_t heightPixels,
                                              SDL_GPUCopyPass* copies) noexcept {
    const auto pixelCount = static_cast<std::uint64_t>(widthPixels) * heightPixels;
    if (channels.size() % 4U != 0U || channels.size() / 4U != pixelCount) {
        SDL_SetError("Four-channel float texture dimensions differ from its pixel data");
        return nullptr;
    }
    return uploadSampledTexture(gpuDevice, channels.data(), widthPixels, heightPixels,
                                SDL_GPU_TEXTUREFORMAT_R32G32B32A32_FLOAT, 4U * sizeof(float), copies);
}

} // namespace derivean::render::device
