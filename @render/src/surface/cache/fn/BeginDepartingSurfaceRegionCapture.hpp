#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

bool beginAsyncDepartingRegionCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& departingAnchor,
    const engine::voxel::SurfaceAnchor& protectedTargetAnchor,
    std::uint64_t executedStepCount
);

} // namespace derivean::render::simulation
