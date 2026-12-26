#include "device/fn/UploadTexture2dArrayResources.hpp"

#include "device/fn/StageDeviceUpload.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstring>
#include <limits>

namespace derivean::render::device {
namespace {

constexpr std::size_t maximumSupportedMipLevels = 32U;
constexpr std::uint64_t textureSliceAlignmentBytes = 512ULL;

struct Texture2dArrayStagingLayout {
    std::uint32_t mipLevelCount = 0U;
    std::uint32_t alignedLayerStrideBytes = 0U;
    std::uint32_t totalTransferBytes = 0U;
    std::array<std::uint32_t, maximumSupportedMipLevels> mipOffsetsWithinLayer{};
    std::array<std::uint32_t, maximumSupportedMipLevels> mipByteSizes{};
};

[[nodiscard]] std::uint64_t alignUpToSliceBoundary(std::uint64_t unalignedOffset) noexcept {
    return (unalignedOffset + textureSliceAlignmentBytes - 1ULL) & ~(textureSliceAlignmentBytes - 1ULL);
}

[[nodiscard]] bool buildTexture2dArrayStagingLayout(std::span<const std::span<const std::uint8_t>> layerMipLevelBytes,
                                                    std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                    std::uint32_t layerCount,
                                                    Texture2dArrayStagingLayout& layoutOut) noexcept {
    if (layerMipLevelBytes.size() % layerCount != 0U) {
        SDL_SetError("Mipmapped 2D array texture slice count must be a multiple of layer count");
        return false;
    }

    const std::size_t derivedMipCount = layerMipLevelBytes.size() / layerCount;
    std::uint32_t validMipLimit = 1U;
    for (std::uint32_t longestSide = std::max(widthPixels, heightPixels); longestSide > 1U; longestSide >>= 1U) {
        ++validMipLimit;
    }
    if (derivedMipCount == 0U || derivedMipCount > validMipLimit || derivedMipCount > maximumSupportedMipLevels) {
        SDL_SetError("Mipmapped 2D array texture mip level count exceeds valid texture bounds");
        return false;
    }

    constexpr std::uint64_t maximumTransferBytes = std::numeric_limits<std::uint32_t>::max();
    constexpr std::uint64_t maximumTexelsPerSlice = maximumTransferBytes / 4ULL;
    std::uint64_t layerByteCursor = 0ULL;
    for (std::size_t mipLevel = 0U; mipLevel < derivedMipCount; ++mipLevel) {
        const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
        const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
        if (static_cast<std::uint64_t>(levelWidth) > maximumTexelsPerSlice ||
            static_cast<std::uint64_t>(levelHeight) > maximumTexelsPerSlice / levelWidth) {
            SDL_SetError("Mipmapped 2D array texture slice dimensions overflow transfer limits");
            return false;
        }
        const std::uint64_t sliceBytes =
            static_cast<std::uint64_t>(levelWidth) * static_cast<std::uint64_t>(levelHeight) * 4ULL;
        const std::uint64_t alignedOffset = alignUpToSliceBoundary(layerByteCursor);
        if (alignedOffset > maximumTransferBytes || sliceBytes > maximumTransferBytes - alignedOffset) {
            SDL_SetError("Mipmapped 2D array texture layer exceeds transfer buffer capacity");
            return false;
        }
        layoutOut.mipOffsetsWithinLayer[mipLevel] = static_cast<std::uint32_t>(alignedOffset);
        layoutOut.mipByteSizes[mipLevel] = static_cast<std::uint32_t>(sliceBytes);
        layerByteCursor = alignedOffset + sliceBytes;
    }

    const std::uint64_t alignedLayerStride = alignUpToSliceBoundary(layerByteCursor);
    if (alignedLayerStride == 0ULL || alignedLayerStride > maximumTransferBytes ||
        static_cast<std::uint64_t>(layerCount) > maximumTransferBytes / alignedLayerStride) {
        SDL_SetError("Mipmapped 2D array texture total upload exceeds transfer buffer capacity");
        return false;
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < layerCount; ++layerIndex) {
        for (std::size_t mipLevel = 0U; mipLevel < derivedMipCount; ++mipLevel) {
            const std::size_t sliceIndex = static_cast<std::size_t>(layerIndex) * derivedMipCount + mipLevel;
            const auto sliceBytes = layerMipLevelBytes[sliceIndex];
            if (sliceBytes.data() == nullptr || sliceBytes.size() != layoutOut.mipByteSizes[mipLevel]) {
                SDL_SetError("Mipmapped 2D array texture slice payload does not match mip dimensions");
                return false;
            }
        }
    }

    layoutOut.mipLevelCount = static_cast<std::uint32_t>(derivedMipCount);
    layoutOut.alignedLayerStrideBytes = static_cast<std::uint32_t>(alignedLayerStride);
    layoutOut.totalTransferBytes = static_cast<std::uint32_t>(alignedLayerStride * layerCount);
    return true;
}

[[nodiscard]] SDL_GPUTransferBuffer* populateTexture2dArrayStagingBuffer(
    SDL_GPUDevice* gpuDevice, std::span<const std::span<const std::uint8_t>> layerMipLevelBytes,
    std::uint32_t layerCount, const Texture2dArrayStagingLayout& layout) noexcept {
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        layout.totalTransferBytes,
        0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (stagingBuffer == nullptr) {
        return nullptr;
    }

    auto* mappedBytes = static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, false));
    if (mappedBytes == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return nullptr;
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < layerCount; ++layerIndex) {
        const std::size_t layerBaseOffset = static_cast<std::size_t>(layerIndex) * layout.alignedLayerStrideBytes;
        for (std::uint32_t mipLevel = 0U; mipLevel < layout.mipLevelCount; ++mipLevel) {
            const std::size_t sliceIndex = static_cast<std::size_t>(layerIndex) * layout.mipLevelCount + mipLevel;
            const std::size_t destinationOffset = layerBaseOffset + layout.mipOffsetsWithinLayer[mipLevel];
            std::memcpy(mappedBytes + destinationOffset, layerMipLevelBytes[sliceIndex].data(),
                        layout.mipByteSizes[mipLevel]);
        }
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);
    return stagingBuffer;
}

} // namespace

SDL_GPUTexture* uploadTexture2dArrayRgba8Mipmapped(SDL_GPUDevice* gpuDevice,
                                                   std::span<const std::span<const std::uint8_t>> layerMipLevelBytes,
                                                   std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                   std::uint32_t layerCount, SDL_GPUCopyPass* copies) noexcept {
    if (gpuDevice == nullptr || layerMipLevelBytes.empty() || widthPixels == 0U || heightPixels == 0U ||
        layerCount == 0U) {
        SDL_SetError("Invalid mipmapped 2D array texture upload parameters");
        return nullptr;
    }

    Texture2dArrayStagingLayout layout{};
    if (!buildTexture2dArrayStagingLayout(layerMipLevelBytes, widthPixels, heightPixels, layerCount, layout)) {
        return nullptr;
    }

    SDL_GPUTextureCreateInfo textureInformation{};
    textureInformation.type = SDL_GPU_TEXTURETYPE_2D_ARRAY;
    textureInformation.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureInformation.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInformation.width = widthPixels;
    textureInformation.height = heightPixels;
    textureInformation.layer_count_or_depth = layerCount;
    textureInformation.num_levels = layout.mipLevelCount;
    textureInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* textureHandle = SDL_CreateGPUTexture(gpuDevice, &textureInformation);
    if (textureHandle == nullptr) {
        return nullptr;
    }

    SDL_GPUTransferBuffer* stagingBuffer =
        populateTexture2dArrayStagingBuffer(gpuDevice, layerMipLevelBytes, layerCount, layout);
    if (stagingBuffer == nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }

    const bool uploaded =
        submitStagedCopyPass(gpuDevice, stagingBuffer, copies,
                             [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) noexcept {
                                 for (std::uint32_t layerIndex = 0U; layerIndex < layerCount; ++layerIndex) {
                                     const std::uint32_t layerBaseOffset = layerIndex * layout.alignedLayerStrideBytes;
                                     for (std::uint32_t mipLevel = 0U; mipLevel < layout.mipLevelCount; ++mipLevel) {
                                         const std::uint32_t levelWidth = std::max(widthPixels >> mipLevel, 1U);
                                         const std::uint32_t levelHeight = std::max(heightPixels >> mipLevel, 1U);
                                         SDL_GPUTextureTransferInfo transferSource{};
                                         transferSource.transfer_buffer = transferBuffer;
                                         transferSource.offset =
                                             layerBaseOffset + layout.mipOffsetsWithinLayer[mipLevel];
                                         transferSource.pixels_per_row = levelWidth;
                                         transferSource.rows_per_layer = levelHeight;
                                         SDL_GPUTextureRegion textureRegion{};
                                         textureRegion.texture = textureHandle;
                                         textureRegion.mip_level = mipLevel;
                                         textureRegion.layer = layerIndex;
                                         textureRegion.w = levelWidth;
                                         textureRegion.h = levelHeight;
                                         textureRegion.d = 1U;
                                         SDL_UploadToGPUTexture(copyPass, &transferSource, &textureRegion, false);
                                     }
                                 }
                             });
    if (!uploaded) {
        SDL_ReleaseGPUTexture(gpuDevice, textureHandle);
        return nullptr;
    }
    return textureHandle;
}

} // namespace derivean::render::device
