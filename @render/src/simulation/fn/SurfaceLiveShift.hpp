#pragma once

#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Records a kinematic shift after its boundary snapshot is ready. A rejected shift stays queued.
void recordPendingLiveSurfaceShift(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
