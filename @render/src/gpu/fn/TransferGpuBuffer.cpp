#include "gpu/fn/TransferGpuBuffer.hpp"
#include <cstring>

namespace derivean::render::simulation {

bool uploadBufferWithinCommandBuffer(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount,
    bool cycleDestinationBuffer
) noexcept {
    if (gpuDevice == nullptr || commandBuffer == nullptr || destinationBuffer == nullptr ||
        uploadStagingBuffer == nullptr || sourceDataPointer == nullptr || byteCount == 0U) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, uploadStagingBuffer, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, uploadStagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    SDL_GPUTransferBufferLocation transferSource{uploadStagingBuffer, 0U};
    SDL_GPUBufferRegion bufferDestination{destinationBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &transferSource, &bufferDestination, cycleDestinationBuffer);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

bool uploadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* destinationBuffer,
    SDL_GPUTransferBuffer* uploadStagingBuffer,
    const void* sourceDataPointer,
    std::uint32_t byteCount
) noexcept {
    if (gpuDevice == nullptr || destinationBuffer == nullptr || uploadStagingBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!uploadBufferWithinCommandBuffer(
            gpuDevice,
            commandBuffer,
            destinationBuffer,
            uploadStagingBuffer,
            sourceDataPointer,
            byteCount
        )) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(gpuDevice, fence);
    return true;
}

bool downloadBufferBlocking(
    SDL_GPUDevice* gpuDevice,
    SDL_GPUBuffer* sourceBuffer,
    SDL_GPUTransferBuffer* downloadStagingBuffer,
    void* destinationDataPointer,
    std::uint32_t byteCount
) noexcept {
    if (gpuDevice == nullptr || sourceBuffer == nullptr || downloadStagingBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, byteCount};
    SDL_GPUTransferBufferLocation destinationLocation{downloadStagingBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool completed = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(gpuDevice, fence);
    if (!completed) {
        return false;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, downloadStagingBuffer, false);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(destinationDataPointer, mappedPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice, downloadStagingBuffer);
    return true;
}

} // namespace derivean::render::simulation
