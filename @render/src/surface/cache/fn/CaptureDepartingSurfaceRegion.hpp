#pragma once

#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Advances an active non-blocking departing-region GPU->RAM capture by one 8 MiB slice (waitForCompletion=false)
// or completes all remaining slices synchronously (waitForCompletion=true) and retires its GPU fence (#111).
void advancePendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    bool waitForCompletion
);

// Cleanly waits for and releases any in-flight async capture fence before clearing caches or shutting down (#111).
void discardPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept;

void abortPendingAsyncSurfaceCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept;

} // namespace derivean::render::simulation
