#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <thread>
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
        activeDomainIdentityKey_.reset();
        activeDesiredTileKey_.reset();
        activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
        activeJobStopSource_.request_stop();
        pendingWork_.store(false, std::memory_order_release);
        hasCompletedResult_.store(false, std::memory_order_release);
    }
    workerThread_.request_stop();
    wakeCondition_.notify_all();
}

void SurfaceFlowTileCatchUpWorker::updateLatestSessionElapsedSeconds(double sessionElapsedSeconds) noexcept {
    if (std::isfinite(sessionElapsedSeconds) && sessionElapsedSeconds >= 0.0) {
        latestRequestedSessionSeconds_.store(sessionElapsedSeconds, std::memory_order_release);
    }
}

void SurfaceFlowTileCatchUpWorker::requestCatchUp(std::shared_ptr<const planetRun::Snapshot> snapshot,
                                                  const WorldSurfaceFlowTileKey& tileKey,
                                                  std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain,
                                                  double targetSessionElapsedSeconds) {
    if (!snapshot) {
        return;
    }
    const double safeTargetSeconds = (std::isfinite(targetSessionElapsedSeconds) && targetSessionElapsedSeconds >= 0.0)
                                         ? targetSessionElapsedSeconds
                                         : 0.0;
    latestRequestedSessionSeconds_.store(safeTargetSeconds, std::memory_order_release);
    const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
    const WorldSurfaceFlowTileKey domainIdentityKey = canonicalDomainIdentityKey(tileKey, radiusMeters);
    {
        const std::lock_guard lock{mutex_};
        if (shuttingDown_) {
            return;
        }
        // Avoid cancelling and restarting work that is already queued or running for the exact same canonical domain.
        if (pendingRequest_ && pendingRequest_->domainIdentityKey == domainIdentityKey) {
            pendingRequest_->tileKey = tileKey;
            pendingRequest_->targetSessionElapsedSeconds =
                std::max(pendingRequest_->targetSessionElapsedSeconds, safeTargetSeconds);
            return;
        }
        if (!pendingRequest_ && activeDomainIdentityKey_ && *activeDomainIdentityKey_ == domainIdentityKey &&
            pendingWork_.load(std::memory_order_acquire)) {
            activeDesiredTileKey_ = tileKey;
            return;
        }
        if (completedResult_ &&
            canonicalDomainIdentityKey(completedResult_->tileKey, radiusMeters) == domainIdentityKey) {
            completedResult_->tileKey = tileKey;
            completedResult_->domain.activeTileKey = tileKey;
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
            .domainIdentityKey = domainIdentityKey,
            .archivedDomain = std::move(archivedDomain),
            .targetSessionElapsedSeconds = safeTargetSeconds,
        };
        pendingWork_.store(true, std::memory_order_release);
    }
    wakeCondition_.notify_one();
}

std::optional<CompletedSurfaceFlowDomainCatchUp> SurfaceFlowTileCatchUpWorker::takeCompletedCatchUp() {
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
    activeDomainIdentityKey_.reset();
    activeDesiredTileKey_.reset();
    pendingWork_.store(false, std::memory_order_release);
    hasCompletedResult_.store(false, std::memory_order_release);
}

void SurfaceFlowTileCatchUpWorker::runWorkerLoop(std::stop_token threadStopToken) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    core::WorkQueue privateWorkQueue{std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 4U)};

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
            activeDomainIdentityKey_ = request.domainIdentityKey;
            activeDesiredTileKey_ = request.tileKey;
            activeJobStopSource_ = std::stop_source{};
            jobStopToken = activeJobStopSource_.get_token();
        }

        // Catch up the complete canonical coupled domain privately (multi-threaded bitwise == single-threaded).
        auto prepared = buildAndCatchUpSurfaceFlowDomainPrivately(
            *request.snapshot, request.tileKey, std::move(request.archivedDomain), request.targetSessionElapsedSeconds,
            jobStopToken, &privateWorkQueue, &latestRequestedSessionSeconds_);

        const std::lock_guard lock{mutex_};
        const WorldSurfaceFlowTileKey finalTileKey = activeDesiredTileKey_.value_or(request.tileKey);
        activeDomainIdentityKey_.reset();
        activeDesiredTileKey_.reset();
        const bool stillLatest =
            !shuttingDown_ && request.requestGeneration == activeGeneration_.load(std::memory_order_acquire);
        if (stillLatest && prepared) {
            prepared->activeTileKey = finalTileKey;
            completedResult_ = CompletedSurfaceFlowDomainCatchUp{
                .requestGeneration = request.requestGeneration,
                .tileKey = finalTileKey,
                .domain = std::move(*prepared),
            };
            hasCompletedResult_.store(true, std::memory_order_release);
        }
        if (!pendingRequest_) {
            pendingWork_.store(false, std::memory_order_release);
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
