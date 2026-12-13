#pragma once

#include "thermal-globe/schema/ResizableStorageBuffer.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

void releaseResizableStorageBuffer(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot) noexcept;

[[nodiscard]] bool stageResizableStorageBufferUpload(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                                     std::span<const glm::vec4> colors,
                                                     std::span<const double> heightsMeters,
                                                     bool cycleTransfer) noexcept;

void recordResizableStorageBufferCopy(SDL_GPUCopyPass* copyPass, const ResizableStorageBuffer& slot,
                                      std::uint32_t byteCount, bool cycleDestination) noexcept;

} // namespace derivean::render::world
