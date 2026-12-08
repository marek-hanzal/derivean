#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Executes race-free V-cycle two-way AMR coupling with conservative exterior-ring reflux (Berger & Colella 1989).
void dispatchTwoWaySurfaceCoupling(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources
) noexcept;

} // namespace derivean::render::simulation
