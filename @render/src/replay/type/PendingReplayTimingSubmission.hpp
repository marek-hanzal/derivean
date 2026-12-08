#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::simulation {

struct PendingReplayTimingSubmission {
    SDL_GPUFence* submissionFence = nullptr;
    std::uint32_t physicsEventCount = 0U;
    std::uint64_t dispatchStartSteadyClockNanoseconds = 0ULL;
};

} // namespace derivean::render::simulation
