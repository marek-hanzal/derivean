#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <cstring>

namespace derivean::render::device {

template <typename CopyCallback>
[[nodiscard]] inline bool submitStagedCopyPass(SDL_GPUDevice* graphicsDevice, SDL_GPUTransferBuffer* stagingBuffer,
                                               SDL_GPUCopyPass* borrowedCopyPass,
                                               CopyCallback&& recordCopyPass) noexcept {
    if (borrowedCopyPass != nullptr) {
        recordCopyPass(borrowedCopyPass, stagingBuffer);
        // SDL retains the recorded transfer until the command buffer completes or is cancelled.
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, stagingBuffer);
        return true;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, stagingBuffer);
        return false;
    }

    recordCopyPass(copyPass, stagingBuffer);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(graphicsDevice, stagingBuffer);
    return submitted;
}

template <typename CopyCallback>
[[nodiscard]] inline bool stageDeviceUpload(SDL_GPUDevice* graphicsDevice, const void* sourceDataPointer,
                                            std::uint32_t byteCount, SDL_GPUCopyPass* borrowedCopyPass,
                                            CopyCallback&& recordCopyPass) noexcept {
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(graphicsDevice, &transferInformation);
    if (stagingBuffer == nullptr) {
        return false;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(graphicsDevice, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, stagingBuffer);
        return false;
    }
    std::memcpy(mappedPointer, sourceDataPointer, byteCount);
    SDL_UnmapGPUTransferBuffer(graphicsDevice, stagingBuffer);

    return submitStagedCopyPass(graphicsDevice, stagingBuffer, borrowedCopyPass, recordCopyPass);
}

} // namespace derivean::render::device
