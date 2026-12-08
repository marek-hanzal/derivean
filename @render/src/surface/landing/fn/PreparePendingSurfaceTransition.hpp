#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Initiates any pending planetary landing switch: protects target before LRU eviction, saves departing
// region, resolves hot-cached / evicted / nearby-shifted / unvisited destinations, and queues replay.
void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
