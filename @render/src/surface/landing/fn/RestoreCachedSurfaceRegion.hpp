#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

bool restoreCachedSurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    CachedSurfaceRegion& cachedTarget,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    double planetRadius,
    std::uint64_t executedStepCount
);

} // namespace derivean::render::simulation
