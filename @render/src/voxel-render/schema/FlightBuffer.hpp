#pragma once
#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>

namespace derivean::render {
struct FlightBuffer {
    std::shared_ptr<SDL_GPUBuffer> handle;
    std::uint32_t count;
    bool eyeRelative;
};
} // namespace derivean::render
