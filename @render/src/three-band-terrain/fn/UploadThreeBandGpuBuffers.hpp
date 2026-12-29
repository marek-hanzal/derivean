#pragma once

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::world::detail {

struct GpuBufferUploadSlice {
    SDL_GPUBufferUsageFlags bufferUsage = 0U;
    std::span<const std::byte> payloadBytes{};
    SDL_GPUBuffer** gpuBufferInOut = nullptr;
    std::uint32_t* capacityBytesInOut = nullptr;
};

// Reallocates destination GPU buffers when needed, packs all non-empty payload slices into a single grow-only pooled
// SDL_GPUTransferBuffer (cycled on map to avoid GPU stalls), and executes a single SDL_GPUCopyPass for the batch.
[[nodiscard]] inline bool ensureAndUploadGpuBufferBatch(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                        std::span<const GpuBufferUploadSlice> slices,
                                                        SDL_GPUTransferBuffer*& uploadTransferBufferInOut,
                                                        std::uint32_t& uploadTransferCapacityBytesInOut) noexcept {
    if (device == nullptr || commandBuffer == nullptr || slices.empty()) {
        return true;
    }

    constexpr std::size_t maximumBatchSlices = 8U;
    std::array<std::uint32_t, maximumBatchSlices> sliceOffsets{};
    std::uint32_t totalStagingBytes = 0U;
    const std::size_t sliceCount = slices.size();
    if (sliceCount > maximumBatchSlices) {
        return false;
    }

    for (std::size_t index = 0U; index < sliceCount; ++index) {
        const GpuBufferUploadSlice& slice = slices[index];
        if (slice.payloadBytes.empty() || slice.gpuBufferInOut == nullptr || slice.capacityBytesInOut == nullptr) {
            continue;
        }
        const auto requiredBytes = static_cast<std::uint32_t>(slice.payloadBytes.size());
        if (*slice.gpuBufferInOut == nullptr || *slice.capacityBytesInOut < requiredBytes) {
            const std::uint32_t allocatedBytes = (requiredBytes + 4095U) & ~4095U;
            const SDL_GPUBufferCreateInfo bufferCreateInformation{slice.bufferUsage, allocatedBytes, 0U};
            SDL_GPUBuffer* replacementBuffer = SDL_CreateGPUBuffer(device, &bufferCreateInformation);
            if (replacementBuffer == nullptr) {
                return false;
            }
            if (*slice.gpuBufferInOut != nullptr) {
                SDL_ReleaseGPUBuffer(device, *slice.gpuBufferInOut);
            }
            *slice.gpuBufferInOut = replacementBuffer;
            *slice.capacityBytesInOut = allocatedBytes;
        }
        totalStagingBytes = (totalStagingBytes + 15U) & ~15U;
        sliceOffsets[index] = totalStagingBytes;
        totalStagingBytes += requiredBytes;
    }

    if (totalStagingBytes == 0U) {
        return true;
    }

    if (uploadTransferBufferInOut == nullptr || uploadTransferCapacityBytesInOut < totalStagingBytes) {
        const std::uint32_t allocatedTransferBytes = (totalStagingBytes + 65535U) & ~65535U;
        const SDL_GPUTransferBufferCreateInfo transferCreateInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                                        allocatedTransferBytes, 0U};
        SDL_GPUTransferBuffer* replacementTransfer = SDL_CreateGPUTransferBuffer(device, &transferCreateInformation);
        if (replacementTransfer == nullptr) {
            return false;
        }
        if (uploadTransferBufferInOut != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadTransferBufferInOut);
        }
        uploadTransferBufferInOut = replacementTransfer;
        uploadTransferCapacityBytesInOut = allocatedTransferBytes;
    }

    auto* mappedBytes = static_cast<std::byte*>(SDL_MapGPUTransferBuffer(device, uploadTransferBufferInOut, true));
    if (mappedBytes == nullptr) {
        return false;
    }
    for (std::size_t index = 0U; index < sliceCount; ++index) {
        const GpuBufferUploadSlice& slice = slices[index];
        if (!slice.payloadBytes.empty() && slice.gpuBufferInOut != nullptr) {
            std::memcpy(mappedBytes + sliceOffsets[index], slice.payloadBytes.data(), slice.payloadBytes.size());
        }
    }
    SDL_UnmapGPUTransferBuffer(device, uploadTransferBufferInOut);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    for (std::size_t index = 0U; index < sliceCount; ++index) {
        const GpuBufferUploadSlice& slice = slices[index];
        if (slice.payloadBytes.empty() || slice.gpuBufferInOut == nullptr) {
            continue;
        }
        const SDL_GPUTransferBufferLocation sourceLocation{uploadTransferBufferInOut, sliceOffsets[index]};
        const SDL_GPUBufferRegion destinationRegion{*slice.gpuBufferInOut, 0U,
                                                    static_cast<std::uint32_t>(slice.payloadBytes.size())};
        SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

inline void releaseThreeBandGpuBuffers(SDL_GPUDevice* device, std::span<SDL_GPUBuffer** const> buffers,
                                       SDL_GPUTransferBuffer*& uploadTransferBuffer) noexcept {
    if (device != nullptr) {
        for (SDL_GPUBuffer** bufferPointer : buffers) {
            if (bufferPointer != nullptr && *bufferPointer != nullptr) {
                SDL_ReleaseGPUBuffer(device, *bufferPointer);
            }
        }
        if (uploadTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, uploadTransferBuffer);
        }
    }
    for (SDL_GPUBuffer** bufferPointer : buffers) {
        if (bufferPointer != nullptr) {
            *bufferPointer = nullptr;
        }
    }
    uploadTransferBuffer = nullptr;
}

} // namespace derivean::render::world::detail
