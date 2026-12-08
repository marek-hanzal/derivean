#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::test {

inline void stepEngineDesktopOrder(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    simulationEngine.pollCompletedReadbacks(worldState, false);
    const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, stepDeltaSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    simulationEngine.dispatchFrameSimulation(
        commandBuffer,
        worldState,
        consumedSeconds,
        false);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    }
    simulationEngine.trackSubmittedFence(fence);
}

} // namespace derivean::application::test
