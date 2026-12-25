#pragma once

#include "thermal-globe/schema/ResizableStorageBuffer.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <span>

namespace derivean::render::world {

struct InitialResizableStorageUpload {
    ResizableStorageBuffer* slot = nullptr;
    const void* sourceData = nullptr;
    std::uint32_t byteCount = 0U;
};

void releaseResizableStorageBuffer(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot) noexcept;

[[nodiscard]] bool stageResizableStorageBufferUpload(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                                     const void* sourceData, std::uint32_t byteCount,
                                                     bool cycleTransfer, bool& reallocatedOut) noexcept;

void recordResizableStorageBufferCopy(SDL_GPUCopyPass* copyPass, const ResizableStorageBuffer& slot,
                                      std::uint32_t byteCount, bool cycleDestination) noexcept;

[[nodiscard]] bool uploadInitialResizableStorageBuffers(
    SDL_GPUDevice* graphicsDevice, std::span<const InitialResizableStorageUpload> initialUploads) noexcept;

} // namespace derivean::render::world
