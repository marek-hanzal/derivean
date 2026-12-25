#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"

#include <algorithm>
#include <bit>
#include <cstring>

namespace derivean::render::world {

namespace {

[[nodiscard]] bool ensureResizableStorageBufferCapacity(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                                        std::uint32_t requiredBytes, bool& reallocatedOut) noexcept {
    reallocatedOut = false;
    const std::uint32_t minimumBytes = std::max(requiredBytes, 16U);
    if (slot.buffer != nullptr && slot.transfer != nullptr && slot.capacityBytes >= minimumBytes) {
        return true;
    }
    const std::uint32_t allocatedBytes = std::bit_ceil(minimumBytes);
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, allocatedBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes, 0U};
    auto* newBuffer = SDL_CreateGPUBuffer(graphicsDevice, &storageInformation);
    if (newBuffer == nullptr) {
        return false;
    }
    auto* newTransfer = SDL_CreateGPUTransferBuffer(graphicsDevice, &transferInformation);
    if (newTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(graphicsDevice, newBuffer);
        return false;
    }
    releaseResizableStorageBuffer(graphicsDevice, slot);
    slot.buffer = newBuffer;
    slot.transfer = newTransfer;
    slot.capacityBytes = allocatedBytes;
    reallocatedOut = true;
    return true;
}

} // namespace

void releaseResizableStorageBuffer(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot) noexcept {
    if (slot.transfer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, slot.transfer);
        slot.transfer = nullptr;
    }
    if (slot.buffer != nullptr) {
        SDL_ReleaseGPUBuffer(graphicsDevice, slot.buffer);
        slot.buffer = nullptr;
    }
    slot.capacityBytes = 0U;
}

bool stageResizableStorageBufferUpload(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                       const void* sourceData, std::uint32_t byteCount, bool cycleTransfer,
                                       bool& reallocatedOut) noexcept {
    if (!ensureResizableStorageBufferCapacity(graphicsDevice, slot, byteCount, reallocatedOut)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(graphicsDevice, slot.transfer, cycleTransfer);
    if (mappedMemory == nullptr) {
        return false;
    }
    std::memcpy(mappedMemory, sourceData, byteCount);
    SDL_UnmapGPUTransferBuffer(graphicsDevice, slot.transfer);
    return true;
}

void recordResizableStorageBufferCopy(SDL_GPUCopyPass* copyPass, const ResizableStorageBuffer& slot,
                                      std::uint32_t byteCount, bool cycleDestination) noexcept {
    const SDL_GPUTransferBufferLocation source{slot.transfer, 0U};
    const SDL_GPUBufferRegion destination{slot.buffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, cycleDestination);
}

bool uploadInitialResizableStorageBuffers(SDL_GPUDevice* graphicsDevice,
                                          std::span<const InitialResizableStorageUpload> initialUploads) noexcept {
    for (const InitialResizableStorageUpload& entry : initialUploads) {
        bool reallocated = false;
        if (!stageResizableStorageBufferUpload(graphicsDevice, *entry.slot, entry.sourceData, entry.byteCount, false,
                                               reallocated)) {
            return false;
        }
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        return false;
    }
    for (const InitialResizableStorageUpload& entry : initialUploads) {
        recordResizableStorageBufferCopy(copyPass, *entry.slot, entry.byteCount, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    return SDL_SubmitGPUCommandBuffer(commandBuffer);
}

} // namespace derivean::render::world
