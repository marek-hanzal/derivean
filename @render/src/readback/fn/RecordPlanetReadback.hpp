#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

struct GpuSimulationResources;

void recordPlanetReadback(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    bool requestReadback
);

} // namespace derivean::render::simulation
