#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <atomic>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

inline constexpr double maximumWorkerLiveChaseSeconds = 15.0;

// Advances activeDomainTiles inside privateStore in cancellable canonical substep batches up to the target clock.
[[nodiscard]] std::expected<void, std::string> advancePrivateDomainTilesToTarget(
    PersistentSurfaceFlowStore& privateStore, std::span<LocalSurfaceFlowPatch* const> activeDomainTiles,
    double safeTargetSeconds, std::stop_token cancellation, core::WorkQueue* workQueue,
    const std::atomic<double>* latestTargetSessionElapsedSeconds);

// Moves all tiles, seam discharges, seam histories, and deferred seam obligations out of privateStore into a bundle.
[[nodiscard]] PreparedSurfaceFlowDomain packagePreparedDomainFromPrivateStore(
    PersistentSurfaceFlowStore& privateStore, const WorldSurfaceFlowTileKey& activeTileKey);

} // namespace derivean::engine::surfaceFlowPatch
