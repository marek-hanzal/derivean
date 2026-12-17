#pragma once

#include "surface-flow-patch/fn/EvaluateConvectiveCrustFoundering.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstdint>
#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Allocates and initializes the header metadata and cell arrays for a LocalSurfaceFlowSnapshot.
[[nodiscard]] std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> allocateLocalSurfaceFlowSnapshotBuffer(
    LocalSurfaceFlowPatch& patch, std::uint32_t snapshotSideCells, std::uint64_t explicitPatchRevision = 0U);

// Computes peak wave height, peak solidified thickness, total solidified volume, and ambient quiescent skin state.
void populateActiveSurfaceFlowSnapshotTelemetry(const LocalSurfaceFlowPatch& patch,
                                                surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot) noexcept;

// Summarizes live chilled-plate vs incandescent-rift skin temperatures directly from activePatch's committed cells
// so unvisited wet apron cells track continuous world-fixed rift angles without barcode smearing across tile borders.
[[nodiscard]] ActiveTileConvectiveThermalSummary summarizeActiveTileConvectiveTemperatures(
    const LocalSurfaceFlowPatch& activePatch) noexcept;

// Smoothly extrapolates activePatch's nearest wet rim elevation and skin-temperature deltas across unvisited wet
// display-apron cells outside +-64 m using a C^2 quintic taper over 24 m while keeping dry apron cells phase-isolated.
void blendUnvisitedNeighborhoodApronCell(const LocalSurfaceFlowPatch& activePatch,
                                         const surfaceExplorer::LocalSurfaceFlowSnapshot& snapshot,
                                         double localEastMeters, double localSouthMeters, double baseElevationMeters,
                                         float baseTemperatureKelvin, float baseMobileDepthMeters,
                                         const ActiveTileConvectiveThermalSummary& convectiveSummary,
                                         double& elevationMetersOut, float& temperatureKelvinOut) noexcept;

// Publishes a lightweight ambient-only quiescent cooling snapshot when local wave simulation is detached
// (e.g., high altitude or fast flight) so distant molten ocean cooling remains coherent without dynamic chunks.
[[nodiscard]] std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishAmbientOnlySurfaceFlowSnapshot(
    QuiescentAmbientOceanReference& reference, double sessionElapsedSeconds,
    std::uint64_t completedCanonicalSubsteps = 0U);

// Publishes an immutable LocalSurfaceFlowSnapshot from a single standalone patch's authoritative solver state.
// When explicitPatchRevision is nonzero, assigns that globally monotonic revision to both patch and snapshot.
[[nodiscard]] std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishLocalSurfaceFlowSnapshot(
    LocalSurfaceFlowPatch& patch, std::uint64_t explicitPatchRevision = 0U);

// Publishes a seamless 128 x 128 (256 m x 256 m) neighborhood LocalSurfaceFlowSnapshot centered on activePatch.
// Every world coordinate inside the snapshot reads strictly from its unique canonical owning tile across
// store.tiles (hot cache) and store.archivedTiles (cold archive), never from a duplicate overlapping simulation.
[[nodiscard]] std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot>
publishPersistentSurfaceFlowNeighborhoodSnapshot(const PersistentSurfaceFlowStore& store,
                                                 LocalSurfaceFlowPatch& activePatch,
                                                 std::uint64_t explicitPatchRevision = 0U,
                                                 core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
