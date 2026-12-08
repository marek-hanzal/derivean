#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

double dispatchRadiativeTimeJumpOnResources(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
);

} // namespace derivean::render::simulation
