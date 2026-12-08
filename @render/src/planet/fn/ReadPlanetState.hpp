#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::simulation {

// Polls or waits for an in-flight asynchronous planet+mantle readback and publishes cells, mantle
// layers, epoch, diagnostics, and generation atomically only when both download buffers map and copy
// cleanly. Retires the completed fence cleanly on failure without mutating published state (#142).
bool harvestCompletedPlanetReadback(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
);

// Tests the host snapshot against the same submitted GPU state that blocking readback would copy.
bool hasCurrentPlanetSnapshot(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
) noexcept;

// Blocking GPU -> CPU download of the submitted global SCVT planet state into worldState.
// While `unsubmittedCommandBuffer` holds planet writes, use the protected pre-record slot and epoch (#87).
bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
);

} // namespace derivean::render::simulation
