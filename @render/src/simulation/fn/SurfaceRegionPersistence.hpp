#pragma once

#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "simulation/type/GpuSimulationResources.hpp"
#include "simulation/type/ResidentReplayMemoryAccounting.hpp"
#include "simulation/type/SurfaceRegionPersistenceState.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::simulation {

// Clears all caches/histories and seeds the active region origin record for the current anchor.
// When resources is non-null, cleanly retires any in-flight async departing-region capture fence first.
void resetSurfaceRegionPersistence(
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    bool clearCommittedTimeline,
    const GpuSimulationResources* resources = nullptr
);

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

// Samples the authoritative hosting SCVT planet cell's interior thermal column at `anchor` (#93).
SurfaceAnchorInteriorColumn sampleAuthoritativeHostInteriorColumn(
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& anchor
) noexcept;

// Resolves (and advances when planet sync changed) the deduplicated planetary vertex snapshot epoch (#107).
std::uint64_t resolveCurrentPlanetSnapshotEpoch(
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState
) noexcept;

// Computes complete resident memory accounting across every container owned by persistence (#137).
ResidentReplayMemoryAccounting computeResidentReplayMemoryAccounting(
    const SurfaceRegionPersistenceState& persistence
) noexcept;

// Computes total retained replay metadata bytes (committed event ledger, shifts, modifications,
// visited region records, planet snapshots, persistent site metadata, and rollback buffers, #107, #137).
std::size_t computeRetainedShiftHistoryBytes(const SurfaceRegionPersistenceState& persistence) noexcept;

// Prunes runs older than every resident consumer and enforces the run-count limit once the
// recording frame is resolved, so cancellation can still restore the exact replay prefix (#219).
void compactCommittedSimulationEventLedger(SurfaceRegionPersistenceState& persistence) noexcept;

// Finalizes the rollback snapshot and compacts confirmed shift history before pruning replay events.
void commitPendingFrameSubmission(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept;

// Records an incremental kinematic shift (e.g. player walking or flying) into the active region's history.
void recordActiveRegionShift(
    SurfaceRegionPersistenceState& persistence,
    const engine::voxel::SurfaceAnchor& updatedAnchor,
    double shiftDeltaEastMeters,
    double shiftDeltaNorthMeters,
    const glm::vec4& planetFallbackState,
    double planetFallbackSpecificEnthalpyEquivalentKelvin,
    double planetThermalColumnDepthMeters,
    const SurfaceAnchorInteriorColumn& targetInteriorColumn,
    bool updatesInteriorColumn,
    std::uint64_t planetSnapshotEpoch,
    derivean::simulation::material::MaterialIdentifier primaryFluidMaterial,
    bool hasSpatialPatch,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderEastMeters,
    const std::array<double, engine::gpu::gpuSurfaceDomainCount>& postShiftRemainderNorthMeters
);

// Initiates any pending planetary landing switch: protects target before LRU eviction, saves departing
// region, resolves hot-cached / evicted / nearby-shifted / unvisited destinations, and queues replay.
void preparePendingSurfaceTransition(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::render::simulation
