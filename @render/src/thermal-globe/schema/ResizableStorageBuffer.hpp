#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::world {

// Paired GPU graphics storage buffer and upload transfer staging buffer grown by power-of-two capacity.
struct ResizableStorageBuffer {
    SDL_GPUBuffer* buffer = nullptr;
    SDL_GPUTransferBuffer* transfer = nullptr;
    std::uint32_t capacityBytes = 0U;
};

} // namespace derivean::render::world
