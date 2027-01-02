#pragma once

#include <cstdint>

namespace derivean::render::device {

// Per-thread graphics draw-call counter updated during SDL_GPU command-buffer recording.
struct GpuCommandCounters {
    std::uint32_t drawCallCount = 0U;
};

} // namespace derivean::render::device
