#pragma once

#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <utility>

namespace derivean::render::unifiedMemory {

// Uploads contiguous bytes into a GPU buffer via the device's persistent UnifiedMemoryUploadRing when registered, or a
// self-contained staged transfer buffer fallback for standalone unregistered SDL_GPUDevice instances.
[[nodiscard]] inline bool uploadBufferViaUnifiedRingOrStaged(
    SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* destinationBuffer,
    std::uint32_t destinationOffsetBytes, const void* sourceDataPointer, std::uint32_t byteCount, bool cycleDestination,
    UnifiedMemoryUploadRing* explicitUploadRing = nullptr) noexcept {
    if (byteCount == 0U) {
        return true;
    }
    if (gpuDevice == nullptr || commandBuffer == nullptr || destinationBuffer == nullptr ||
        sourceDataPointer == nullptr) {
        return false;
    }
    UnifiedMemoryUploadRing* const resolvedRing =
        explicitUploadRing != nullptr ? explicitUploadRing : findUnifiedMemoryUploadRingForDevice(gpuDevice);
    if (resolvedRing != nullptr) {
        return resolvedRing->uploadBuffer(commandBuffer, destinationBuffer, destinationOffsetBytes, sourceDataPointer,
                                          byteCount, cycleDestination);
    }

    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* const temporaryBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (temporaryBuffer == nullptr) {
        return false;
    }
    void* const mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, temporaryBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, temporaryBuffer);

    SDL_GPUCopyPass* const copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{temporaryBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{destinationBuffer, destinationOffsetBytes, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, cycleDestination);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
    return true;
}

// Zero-initializes a small set of GPU buffers in one coalesced batch (or one temporary zeroed staging buffer fallback).
[[nodiscard]] inline bool zeroFillBuffersViaUnifiedRingOrStaged(
    SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commandBuffer,
    std::span<const std::pair<SDL_GPUBuffer*, std::uint32_t>> destinationBuffers) noexcept {
    if (destinationBuffers.empty()) {
        return true;
    }
    if (gpuDevice == nullptr || commandBuffer == nullptr) {
        return false;
    }
    if (auto* const uploadRing = findUnifiedMemoryUploadRingForDevice(gpuDevice); uploadRing != nullptr) {
        UnifiedMemoryUploadBatch batch = uploadRing->beginBatch();
        if (!batch.isActive()) {
            return false;
        }
        for (const auto& [destinationBuffer, byteCount] : destinationBuffers) {
            if (byteCount == 0U) {
                continue;
            }
            void* const writePointer = batch.reserveBufferUpload(destinationBuffer, 0U, byteCount, false);
            if (writePointer == nullptr) {
                return false;
            }
            std::memset(writePointer, 0, byteCount);
        }
        return batch.flush(commandBuffer);
    }

    std::uint32_t maximumByteCount = 0U;
    for (const auto& [destinationBuffer, byteCount] : destinationBuffers) {
        if (destinationBuffer == nullptr && byteCount > 0U) {
            return false;
        }
        maximumByteCount = std::max(maximumByteCount, byteCount);
    }
    if (maximumByteCount == 0U) {
        return true;
    }
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, maximumByteCount, 0U};
    SDL_GPUTransferBuffer* const temporaryBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (temporaryBuffer == nullptr) {
        return false;
    }
    void* const mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, temporaryBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    std::memset(mappedPointer, 0, maximumByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, temporaryBuffer);

    SDL_GPUCopyPass* const copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation zeroSource{temporaryBuffer, 0U};
    for (const auto& [destinationBuffer, byteCount] : destinationBuffers) {
        if (byteCount == 0U) {
            continue;
        }
        const SDL_GPUBufferRegion destinationRegion{destinationBuffer, 0U, byteCount};
        SDL_UploadToGPUBuffer(copyPass, &zeroSource, &destinationRegion, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
    return true;
}

// Uploads a pair of equal-sized 2D textures in a single 512-byte-aligned coalesced batch (or temporary staging buffer).
// Null source pointers zero-initialize the corresponding texture.
[[nodiscard]] inline bool uploadTexture2dPairViaUnifiedRingOrStaged(
    UnifiedMemoryUploadRing* explicitUploadRing, SDL_GPUDevice* gpuDevice, SDL_GPUCommandBuffer* commandBuffer,
    const std::array<SDL_GPUTexture*, 2U>& destinationTextures, const std::array<const void*, 2U>& sourceBytePointers,
    std::uint32_t widthPixels, std::uint32_t heightPixels, std::uint32_t bytesPerTexture,
    bool cycleDestinationTextures) noexcept {
    if (gpuDevice == nullptr || commandBuffer == nullptr || destinationTextures[0U] == nullptr ||
        destinationTextures[1U] == nullptr || widthPixels == 0U || heightPixels == 0U || bytesPerTexture == 0U) {
        return false;
    }
    UnifiedMemoryUploadRing* const resolvedRing =
        explicitUploadRing != nullptr ? explicitUploadRing : findUnifiedMemoryUploadRingForDevice(gpuDevice);
    if (resolvedRing != nullptr) {
        UnifiedMemoryUploadBatch batch = resolvedRing->beginBatch();
        if (!batch.isActive()) {
            return false;
        }
        for (std::uint32_t index = 0U; index < 2U; ++index) {
            void* const writePointer =
                batch.reserveTextureUpload(destinationTextures[index], widthPixels, heightPixels, 1U, bytesPerTexture,
                                           0U, 0U, widthPixels, heightPixels, cycleDestinationTextures);
            if (writePointer == nullptr) {
                return false;
            }
            if (sourceBytePointers[index] != nullptr) {
                std::memcpy(writePointer, sourceBytePointers[index], bytesPerTexture);
            } else {
                std::memset(writePointer, 0, bytesPerTexture);
            }
        }
        return batch.flush(commandBuffer);
    }

    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, 2U * bytesPerTexture,
                                                              0U};
    SDL_GPUTransferBuffer* const temporaryBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (temporaryBuffer == nullptr) {
        return false;
    }
    auto* const mappedBytes = static_cast<std::byte*>(SDL_MapGPUTransferBuffer(gpuDevice, temporaryBuffer, false));
    if (mappedBytes == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    for (std::uint32_t index = 0U; index < 2U; ++index) {
        std::byte* const slicePointer = mappedBytes + static_cast<std::size_t>(index) * bytesPerTexture;
        if (sourceBytePointers[index] != nullptr) {
            std::memcpy(slicePointer, sourceBytePointers[index], bytesPerTexture);
        } else {
            std::memset(slicePointer, 0, bytesPerTexture);
        }
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, temporaryBuffer);

    SDL_GPUCopyPass* const copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
        return false;
    }
    for (std::uint32_t index = 0U; index < 2U; ++index) {
        const SDL_GPUTextureTransferInfo transferSource{temporaryBuffer, index * bytesPerTexture, widthPixels,
                                                        heightPixels};
        const SDL_GPUTextureRegion destinationRegion{
            destinationTextures[index], 0U, 0U, 0U, 0U, 0U, widthPixels, heightPixels, 1U};
        SDL_UploadToGPUTexture(copyPass, &transferSource, &destinationRegion, cycleDestinationTextures);
    }
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, temporaryBuffer);
    return true;
}

} // namespace derivean::render::unifiedMemory
