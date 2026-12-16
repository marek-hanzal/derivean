#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <expected>
#include <optional>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::engine::surfaceFlowPatch {

// Builds (or restores from cold archive) a canonical world surface-flow tile privately without mutating any
// PersistentSurfaceFlowStore and catches it up deterministically to targetSessionElapsedSeconds in small
// cancellation-checked batches that remain bitwise identical to synchronous catch-up.
[[nodiscard]] std::expected<LocalSurfaceFlowPatch, std::string> buildAndCatchUpSurfaceFlowTilePrivately(
    const planetRun::Snapshot& planetSnapshot, const WorldSurfaceFlowTileKey& tileKey,
    std::optional<ArchivedSurfaceFlowTileState> archivedState, double targetSessionElapsedSeconds,
    std::stop_token cancellation, core::WorkQueue* workQueue = nullptr);

// Commits a privately prepared and caught-up canonical tile into store on the owning thread, finishes any tiny
// residual session-time gap, publishes its seamless neighborhood snapshot, and enforces the hot cache LRU bound.
[[nodiscard]] std::expected<LocalSurfaceFlowPatch*, std::string> commitPreparedPersistentSurfaceFlowTile(
    PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch preparedTile, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
