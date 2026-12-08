#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

struct GpuSimulationResources;

void resolveGpuFrameSubmissionFence(
    GpuSimulationResources& resources,
    SDL_GPUFence* submittedFence,
    bool observeOrbitalTimeJumpCompletion = false
) noexcept;

} // namespace derivean::render::simulation
