#pragma once

#include "simulation/service/GpuSimulationEngine.hpp"

namespace derivean::application::test {

inline bool submitSimulationFrame(
    SDL_GPUCommandBuffer* commandBuffer,
    render::simulation::GpuSimulationEngine& simulation
) {
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulation.trackSubmittedFence(fence);
    return fence != nullptr;
}

} // namespace derivean::application::test
