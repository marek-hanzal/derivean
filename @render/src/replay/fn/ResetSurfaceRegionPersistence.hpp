#pragma once

#include "replay/type/SurfaceRegionPersistenceState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Clears all caches/histories and seeds the active region origin record for the current anchor.
// When resources is non-null, cleanly retires any in-flight async departing-region capture fence first.
void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline,
    const GpuSimulationResources* resources = nullptr
);

} // namespace derivean::render::simulation
