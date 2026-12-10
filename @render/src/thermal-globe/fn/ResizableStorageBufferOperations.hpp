#pragma once

#include "thermal-globe/schema/ResizableStorageBuffer.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

void releaseResizableStorageBuffer(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot) noexcept;

[[nodiscard]] bool stageResizableStorageBufferUpload(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                                     const void* sourceData, std::uint32_t byteCount,
                                                     bool cycleTransfer, bool& reallocatedOut) noexcept;

void recordResizableStorageBufferCopy(SDL_GPUCopyPass* copyPass, const ResizableStorageBuffer& slot,
                                      std::uint32_t byteCount, bool cycleDestination) noexcept;

} // namespace derivean::render::world
