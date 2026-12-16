#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <utility>

namespace derivean::engine::surfaceFlowPatch {

SurfaceFlowTileCatchUpWorker::SurfaceFlowTileCatchUpWorker()
    : workerThread_([this](std::stop_token threadStopToken) {
          runWorkerLoop(std::move(threadStopToken));
      }) {
}

SurfaceFlowTileCatchUpWorker::~SurfaceFlowTileCatchUpWorker() {
    {
        const std::lock_guard lock{mutex_};
        shuttingDown_ = true;
        pendingRequest_.reset();
        completedResult_.reset();
        activeTileKey_.reset();
        activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
        activeJobStopSource_.request_stop();
        pendingWork_.store(false, std::memory_order_release);
        hasCompletedResult_.store(false, std::memory_order_release);
    }
    workerThread_.request_stop();
    wakeCondition_.notify_all();
}

void SurfaceFlowTileCatchUpWorker::requestCatchUp(std::shared_ptr<const planetRun::Snapshot> snapshot,
                                                  const WorldSurfaceFlowTileKey& tileKey,
                                                  std::optional<ArchivedSurfaceFlowTileState> archivedState,
                                                  double targetSessionElapsedSeconds) {
    if (!snapshot) {
        return;
    }
    {
        const std::lock_guard lock{mutex_};
        if (shuttingDown_) {
            return;
        }
        // Avoid cancelling and restarting work that is already running or queued for the exact same tile.
        if (pendingRequest_ && pendingRequest_->tileKey == tileKey) {
            return;
        }
        if (!pendingRequest_ && activeTileKey_ && *activeTileKey_ == tileKey &&
            pendingWork_.load(std::memory_order_acquire)) {
            return;
        }
        if (completedResult_ && completedResult_->tileKey == tileKey) {
            return;
        }

        const std::uint64_t nextGeneration = activeGeneration_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
        activeJobStopSource_.request_stop();
        completedResult_.reset();
        hasCompletedResult_.store(false, std::memory_order_release);
        pendingRequest_ = PendingCatchUpRequest{
            .requestGeneration = nextGeneration,
            .snapshot = std::move(snapshot),
            .tileKey = tileKey,
            .archivedState = std::move(archivedState),
            .targetSessionElapsedSeconds = targetSessionElapsedSeconds,
        };
        pendingWork_.store(true, std::memory_order_release);
    }
    wakeCondition_.notify_one();
}

std::optional<CompletedSurfaceFlowTileCatchUp> SurfaceFlowTileCatchUpWorker::takeCompletedCatchUp() {
    if (!hasCompletedResult_.load(std::memory_order_acquire)) {
        return std::nullopt;
    }
    const std::lock_guard lock{mutex_};
    hasCompletedResult_.store(false, std::memory_order_release);
    if (!completedResult_) {
        return std::nullopt;
    }
    const std::uint64_t latestGeneration = activeGeneration_.load(std::memory_order_acquire);
    if (completedResult_->requestGeneration != latestGeneration) {
        completedResult_.reset();
        return std::nullopt;
    }
    auto result = std::move(completedResult_);
    completedResult_.reset();
    return result;
}

void SurfaceFlowTileCatchUpWorker::cancel() noexcept {
    const std::lock_guard lock{mutex_};
    activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
    activeJobStopSource_.request_stop();
    pendingRequest_.reset();
    completedResult_.reset();
    pendingWork_.store(false, std::memory_order_release);
    hasCompletedResult_.store(false, std::memory_order_release);
}

void SurfaceFlowTileCatchUpWorker::runWorkerLoop(std::stop_token threadStopToken) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);

    while (!threadStopToken.stop_requested()) {
        PendingCatchUpRequest request{};
        std::stop_token jobStopToken{};
        {
            std::unique_lock lock{mutex_};
            wakeCondition_.wait(lock, [&]() noexcept {
                return shuttingDown_ || threadStopToken.stop_requested() || pendingRequest_.has_value();
            });
            if (shuttingDown_ || threadStopToken.stop_requested()) {
                return;
            }
            request = std::move(*pendingRequest_);
            pendingRequest_.reset();
            activeTileKey_ = request.tileKey;
            activeJobStopSource_ = std::stop_source{};
            jobStopToken = activeJobStopSource_.get_token();
        }

        // Catch up completely privately on this background thread (single-threaded bitwise == multi-threaded).
        auto prepared = buildAndCatchUpSurfaceFlowTilePrivately(
            *request.snapshot, request.tileKey, std::move(request.archivedState), request.targetSessionElapsedSeconds,
            jobStopToken, nullptr);

        const std::lock_guard lock{mutex_};
        activeTileKey_.reset();
        const bool stillLatest =
            !shuttingDown_ && request.requestGeneration == activeGeneration_.load(std::memory_order_acquire);
        if (stillLatest && prepared) {
            completedResult_ = CompletedSurfaceFlowTileCatchUp{
                .requestGeneration = request.requestGeneration,
                .tileKey = request.tileKey,
                .patch = std::move(*prepared),
            };
            hasCompletedResult_.store(true, std::memory_order_release);
        }
        if (!pendingRequest_) {
            pendingWork_.store(false, std::memory_order_release);
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
