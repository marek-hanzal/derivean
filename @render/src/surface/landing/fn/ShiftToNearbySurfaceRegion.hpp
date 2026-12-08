#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdint>

namespace derivean::render::simulation {

bool shiftToNearbySurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    const engine::voxel::SurfaceAnchor& committedDepartingAnchor,
    double nearbyShiftDeltaEastMeters,
    double nearbyShiftDeltaNorthMeters,
    std::uint64_t executedStepCount,
    bool wasReplayActive
);

} // namespace derivean::render::simulation
