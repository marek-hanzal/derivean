#pragma once

#include <cstdint>

namespace derivean::render::device {

// Per-thread graphics draw-call and indirect-dispatch counters updated during SDL_GPU command-buffer recording.
struct GpuCommandCounters {
    std::uint32_t drawCallCount = 0U;
    std::uint32_t indirectDrawCallCount = 0U;
    std::uint32_t directDrawCallCount = 0U;
    std::uint32_t indirectComputeDispatchCount = 0U;
};

} // namespace derivean::render::device
