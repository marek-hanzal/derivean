#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowDomainBundle.hpp"
#include "surface-flow-patch/schema/PreparedSurfaceFlowDomain.hpp"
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

struct CompletedSurfaceFlowDomainCatchUp {
    std::uint64_t requestGeneration = 0U;
    WorldSurfaceFlowTileKey tileKey{};
    WorldSurfaceFlowTileKey domainIdentityKey{};
    PreparedSurfaceFlowDomain domain{};
    bool speculativePrefetch = false;
    bool requiresBackgroundTopUp = false;
};

// Owns a dedicated background thread that builds, catches up, and keeps proactively prefetched canonical coupled
// surface-flow domains warm privately without ever blocking the main UI thread or sharing mutable state with
// PersistentSurfaceFlowStore.
class alignas(concurrency::cacheLineAlignmentBytes) SurfaceFlowTileCatchUpWorker final {
  public:
    SurfaceFlowTileCatchUpWorker();
    ~SurfaceFlowTileCatchUpWorker();

    SurfaceFlowTileCatchUpWorker(const SurfaceFlowTileCatchUpWorker&) = delete;
    SurfaceFlowTileCatchUpWorker& operator=(const SurfaceFlowTileCatchUpWorker&) = delete;

    // Non-blocking (< 0.05 ms): queues domain catch-up for tileKey (or promotes an existing speculative prefetch of
    // the same canonical domain in-place without cancelling work). A speculative prefetch never cancels an active
    // non-speculative catch-up.
    void requestCatchUp(std::shared_ptr<const planetRun::Snapshot> snapshot, const WorldSurfaceFlowTileKey& tileKey,
                        std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain,
                        double targetSessionElapsedSeconds, bool speculativePrefetch = false);

    // Non-blocking: returns an already-built domain to the worker for in-place background top-up without rebuilding
    // tiles when live session time outran the synchronous main-thread commit budget.
    void requestPreparedDomainTopUp(const WorldSurfaceFlowTileKey& tileKey,
                                    const WorldSurfaceFlowTileKey& domainIdentityKey,
                                    PreparedSurfaceFlowDomain preparedDomain, double targetSessionElapsedSeconds);

    // Non-blocking lock-free update of the live session clock so an in-flight worker chases elapsed frames and any
    // ready speculative prefetch automatically keeps warm in small background increments.
    void updateLatestSessionElapsedSeconds(double sessionElapsedSeconds) noexcept;

    // Non-blocking lock-free fast path: moves out the latest completed active (non-speculative) domain if ready.
    [[nodiscard]] std::optional<CompletedSurfaceFlowDomainCatchUp> takeCompletedCatchUp();

    // Non-blocking: promotes and moves out a completed domain (active or speculative) if it matches domainIdentityKey,
    // binding its active tile to desiredActiveTileKey.
    [[nodiscard]] std::optional<CompletedSurfaceFlowDomainCatchUp> takeCompletedCatchUpForDomain(
        const WorldSurfaceFlowTileKey& domainIdentityKey, const WorldSurfaceFlowTileKey& desiredActiveTileKey);

    // Non-blocking: returns true iff a completed domain matching domainIdentityKey is currently ready for adoption.
    [[nodiscard]] bool hasReadyDomain(const WorldSurfaceFlowTileKey& domainIdentityKey) const noexcept;

    // Non-blocking: cancels any pending, in-flight, or completed work only if it belongs to domainIdentityKey.
    void cancelIfDomainMatches(const WorldSurfaceFlowTileKey& domainIdentityKey) noexcept;

    // Non-blocking: invalidates any pending, in-flight, or completed work and requests immediate cooperative stop.
    void cancel() noexcept;

    // Returns true iff an active (non-speculative) catch-up request is queued, running, or waiting for adoption.
    [[nodiscard]] bool hasPendingWork() const noexcept {
        return hasActiveNonSpeculativeWork_.load(std::memory_order_acquire);
    }

    // Returns true iff the worker currently has any queued or executing work (active or speculative prefetch).
    [[nodiscard]] bool hasInFlightWork() const noexcept {
        return hasInFlightWork_.load(std::memory_order_acquire);
    }

  private:
    struct PendingCatchUpRequest {
        std::uint64_t requestGeneration = 0U;
        std::shared_ptr<const planetRun::Snapshot> snapshot;
        WorldSurfaceFlowTileKey tileKey{};
        WorldSurfaceFlowTileKey domainIdentityKey{};
        std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain;
        double targetSessionElapsedSeconds = 0.0;
        bool speculativePrefetch = false;
    };

    void refreshAtomicsLocked() noexcept;
    void runWorkerLoop(std::stop_token threadStopToken);

    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex mutex_;
    std::condition_variable wakeCondition_;
    bool shuttingDown_ = false;
    std::optional<PendingCatchUpRequest> pendingRequest_;
    std::optional<WorldSurfaceFlowTileKey> activeDomainIdentityKey_;
    std::optional<WorldSurfaceFlowTileKey> activeDesiredTileKey_;
    bool activeSpeculativePrefetch_ = false;
    std::optional<CompletedSurfaceFlowDomainCatchUp> completedResult_;
    std::stop_source activeJobStopSource_{};

    // Main-thread-written clock and generation atomics isolated on their own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> activeGeneration_{0U};
    std::atomic<double> latestRequestedSessionSeconds_{0.0};

    // Worker-published readiness and elapsed-time atomics isolated on their own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<bool> hasActiveNonSpeculativeWork_{false};
    std::atomic<bool> hasInFlightWork_{false};
    std::atomic<bool> hasCompletedResult_{false};
    std::atomic<bool> completedResultIsSpeculative_{false};
    std::atomic<double> completedDomainElapsedSeconds_{0.0};
    std::jthread workerThread_;
};

} // namespace derivean::engine::surfaceFlowPatch
