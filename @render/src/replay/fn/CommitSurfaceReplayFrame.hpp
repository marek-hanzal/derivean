#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

// Prunes runs older than every resident consumer and enforces the run-count limit once the
// recording frame is resolved, so cancellation can still restore the exact replay prefix (#219).
void compactCommittedSimulationEventLedger(SurfaceRegionPersistenceState& persistence) noexcept;

// Finalizes the rollback snapshot and compacts confirmed shift history before pruning replay events.
void commitPendingFrameSubmission(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept;

} // namespace derivean::render::simulation
