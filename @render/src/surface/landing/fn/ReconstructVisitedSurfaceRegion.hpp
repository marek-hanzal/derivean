#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

bool reconstructVisitedSurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const VisitedSurfaceRegionHistory& evictedHistory,
    std::uint64_t executedStepCount
);

} // namespace derivean::render::simulation
