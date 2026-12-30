#pragma once

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstdint>

namespace derivean::render::device {

// Ensures a paired GPU storage buffer and upload transfer buffer have capacity for at least requiredRecordCount
// elements of recordByteSize, growing by powers of two up to maximumCapacity. Preserves existing handles on failure.
[[nodiscard]] inline bool ensureGrowingUploadStorageBuffer(
    SDL_GPUDevice* device, SDL_GPUBufferUsageFlags storageUsageFlags, std::uint32_t recordByteSize,
    std::uint32_t initialCapacity, std::uint32_t maximumCapacity, std::uint32_t requiredRecordCount,
    SDL_GPUBuffer*& storageBufferInOut, SDL_GPUTransferBuffer*& transferBufferInOut,
    std::uint32_t& capacityCountInOut) noexcept {
    if (capacityCountInOut >= requiredRecordCount && storageBufferInOut != nullptr && transferBufferInOut != nullptr) {
        return true;
    }
    const std::uint32_t clampedRequired = std::min(requiredRecordCount, maximumCapacity);
    const std::uint32_t nextCapacity =
        std::min(maximumCapacity, std::bit_ceil(std::max(clampedRequired, initialCapacity)));
    const std::uint32_t nextBytes = nextCapacity * recordByteSize;

    const SDL_GPUBufferCreateInfo storageBufferDescription{storageUsageFlags, nextBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo transferBufferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextBytes, 0U};
    SDL_GPUBuffer* nextStorage = SDL_CreateGPUBuffer(device, &storageBufferDescription);
    if (nextStorage == nullptr) {
        return false;
    }
    SDL_GPUTransferBuffer* nextTransfer = SDL_CreateGPUTransferBuffer(device, &transferBufferDescription);
    if (nextTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(device, nextStorage);
        return false;
    }
    if (transferBufferInOut != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBufferInOut);
    }
    if (storageBufferInOut != nullptr) {
        SDL_ReleaseGPUBuffer(device, storageBufferInOut);
    }
    storageBufferInOut = nextStorage;
    transferBufferInOut = nextTransfer;
    capacityCountInOut = nextCapacity;
    return true;
}

} // namespace derivean::render::device
