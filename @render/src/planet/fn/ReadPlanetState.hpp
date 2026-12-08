#pragma once

#include "gpu/type/GpuSimulationResources.hpp"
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

// Publishes a blocking copy of the last submitted planet and mantle pair.
bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer = nullptr
);

} // namespace derivean::render::simulation
