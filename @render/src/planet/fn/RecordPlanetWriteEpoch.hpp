#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Snapshots pre-record GPU planet epoch before recording planet writes onto a new unsubmitted command buffer (#87).
void beginPlanetWriteOnCommandBuffer(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer
) noexcept;

} // namespace derivean::render::simulation
