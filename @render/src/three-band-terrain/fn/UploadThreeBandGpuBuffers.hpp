#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::world::detail {

// Reallocates a GPU buffer when its current capacity is smaller than requiredBytes (rounded up cleanly) and records
// an immediate copy-pass upload from a transient transfer buffer into commandBuffer.
[[nodiscard]] inline bool ensureAndUploadGpuBufferBytes(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                        SDL_GPUBufferUsageFlags bufferUsage,
                                                        std::span<const std::byte> payloadBytes,
                                                        SDL_GPUBuffer*& gpuBufferInOut,
                                                        std::uint32_t& capacityBytesInOut) noexcept {
    if (device == nullptr || commandBuffer == nullptr || payloadBytes.empty()) {
        return true;
    }
    const auto requiredBytes = static_cast<std::uint32_t>(payloadBytes.size());
    if (gpuBufferInOut == nullptr || capacityBytesInOut < requiredBytes) {
        const std::uint32_t allocatedBytes = (requiredBytes + 4095U) & ~4095U;
        const SDL_GPUBufferCreateInfo bufferCreateInformation{bufferUsage, allocatedBytes, 0U};
        SDL_GPUBuffer* replacementBuffer = SDL_CreateGPUBuffer(device, &bufferCreateInformation);
        if (replacementBuffer == nullptr) {
            return false;
        }
        if (gpuBufferInOut != nullptr) {
            SDL_ReleaseGPUBuffer(device, gpuBufferInOut);
        }
        gpuBufferInOut = replacementBuffer;
        capacityBytesInOut = allocatedBytes;
    }

    const SDL_GPUTransferBufferCreateInfo transferCreateInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, requiredBytes,
                                                                    0U};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferCreateInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memcpy(mappedPointer, payloadBytes.data(), payloadBytes.size());
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{gpuBufferInOut, 0U, requiredBytes};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

} // namespace derivean::render::world::detail
