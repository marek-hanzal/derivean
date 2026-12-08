#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::simulation {

std::uint32_t dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumMacroStepsPerFrame
);

} // namespace derivean::render::simulation
