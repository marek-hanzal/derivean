#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <stop_token>
#include <thread>

namespace derivean::engine::surfaceFlowPatch {

struct CompletedSurfaceFlowTileCatchUp {
    std::uint64_t requestGeneration = 0U;
    WorldSurfaceFlowTileKey tileKey{};
    LocalSurfaceFlowPatch patch{};
};

// Owns a dedicated background thread that builds and catches up newly entered canonical surface-flow tiles
// privately without ever blocking the main UI thread or sharing mutable state with PersistentSurfaceFlowStore.
class SurfaceFlowTileCatchUpWorker final {
  public:
    SurfaceFlowTileCatchUpWorker();
    ~SurfaceFlowTileCatchUpWorker();

    SurfaceFlowTileCatchUpWorker(const SurfaceFlowTileCatchUpWorker&) = delete;
    SurfaceFlowTileCatchUpWorker& operator=(const SurfaceFlowTileCatchUpWorker&) = delete;

    // Non-blocking (< 0.05 ms): cancels any obsolete in-flight job and queues catch-up for tileKey.
    // Preserves an identical in-flight job already catching up the same tileKey.
    void requestCatchUp(std::shared_ptr<const planetRun::Snapshot> snapshot, const WorldSurfaceFlowTileKey& tileKey,
                        std::optional<ArchivedSurfaceFlowTileState> archivedState, double targetSessionElapsedSeconds);

    // Non-blocking lock-free fast path: moves out the latest completed tile if ready.
    [[nodiscard]] std::optional<CompletedSurfaceFlowTileCatchUp> takeCompletedCatchUp();

    // Non-blocking: invalidates any pending or in-flight catch-up work and requests immediate cooperative stop.
    void cancel() noexcept;

    [[nodiscard]] bool hasPendingWork() const noexcept {
        return pendingWork_.load(std::memory_order_acquire) || hasCompletedResult_.load(std::memory_order_acquire);
    }

  private:
    struct PendingCatchUpRequest {
        std::uint64_t requestGeneration = 0U;
        std::shared_ptr<const planetRun::Snapshot> snapshot;
        WorldSurfaceFlowTileKey tileKey{};
        std::optional<ArchivedSurfaceFlowTileState> archivedState;
        double targetSessionElapsedSeconds = 0.0;
    };

    void runWorkerLoop(std::stop_token threadStopToken);

    mutable std::mutex mutex_;
    std::condition_variable wakeCondition_;
    bool shuttingDown_ = false;
    std::optional<PendingCatchUpRequest> pendingRequest_;
    std::optional<WorldSurfaceFlowTileKey> activeTileKey_;
    std::optional<CompletedSurfaceFlowTileCatchUp> completedResult_;
    std::stop_source activeJobStopSource_{};
    std::atomic<std::uint64_t> activeGeneration_{0U};
    std::atomic<bool> pendingWork_{false};
    std::atomic<bool> hasCompletedResult_{false};
    std::jthread workerThread_;
};

} // namespace derivean::engine::surfaceFlowPatch
