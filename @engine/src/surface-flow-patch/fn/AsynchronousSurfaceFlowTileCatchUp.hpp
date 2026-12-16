#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowDomainBundle.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <atomic>
#include <expected>
#include <optional>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Builds (or restores from cold archive) the complete canonical coupled fluid domain containing tileKey privately
// without mutating any PersistentSurfaceFlowStore, catching all active tiles of the domain up jointly to
// targetSessionElapsedSeconds in small cancellation-checked batches bitwise identical to synchronous catch-up.
[[nodiscard]] std::expected<PreparedSurfaceFlowDomain, std::string> buildAndCatchUpSurfaceFlowDomainPrivately(
    const planetRun::Snapshot& planetSnapshot, const WorldSurfaceFlowTileKey& tileKey,
    std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain, double targetSessionElapsedSeconds,
    std::stop_token cancellation, core::WorkQueue* workQueue = nullptr,
    const std::atomic<double>* latestTargetSessionElapsedSeconds = nullptr);

// Advances an already-built PreparedSurfaceFlowDomain forward in small cancellation-checked canonical batches
// without rebuilding tiles, keeping a proactively prefetched domain synchronized with live session time.
[[nodiscard]] std::expected<void, std::string> advancePreparedSurfaceFlowDomainPrivately(
    PreparedSurfaceFlowDomain& preparedDomain, double targetSessionElapsedSeconds, std::stop_token cancellation,
    core::WorkQueue* workQueue = nullptr, const std::atomic<double>* latestTargetSessionElapsedSeconds = nullptr,
    PersistentSurfaceFlowStore* reusableScratchStore = nullptr);

// Commits a privately prepared and caught-up canonical coupled domain into store on the owning thread, finishes
// any residual session-time gap jointly, publishes activeTileKey's seamless neighborhood snapshot, and enforces
// both hot cache and bounded cold archive limits.
[[nodiscard]] std::expected<LocalSurfaceFlowPatch*, std::string> commitPreparedPersistentSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, PreparedSurfaceFlowDomain preparedDomain, core::WorkQueue* workQueue = nullptr,
    const planetRun::Snapshot* planetSnapshot = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
