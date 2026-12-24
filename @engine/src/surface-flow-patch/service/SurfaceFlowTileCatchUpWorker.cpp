#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PreparedSurfaceFlowDomainMetrics.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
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
        activeSpeculativePrefetch_ = false;
        activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
        activeJobStopSource_.request_stop();
        refreshAtomicsLocked();
    }
    workerThread_.request_stop();
    wakeCondition_.notify_all();
}

void SurfaceFlowTileCatchUpWorker::refreshAtomicsLocked() noexcept {
    const bool pendingActive = pendingRequest_.has_value() && !pendingRequest_->speculativePrefetch;
    const bool runningActive = activeDomainIdentityKey_.has_value() && !activeSpeculativePrefetch_;
    const bool completedActive = completedResult_.has_value() && !completedResult_->speculativePrefetch;
    const bool completedReady = completedResult_.has_value() && !completedResult_->requiresBackgroundTopUp;
    hasActiveNonSpeculativeWork_.store(pendingActive || runningActive || completedActive, std::memory_order_release);
    hasInFlightWork_.store(pendingRequest_.has_value() || activeDomainIdentityKey_.has_value() ||
                               (completedResult_.has_value() && completedResult_->requiresBackgroundTopUp),
                           std::memory_order_release);
    hasCompletedResult_.store(completedReady, std::memory_order_release);
    completedResultIsSpeculative_.store(completedReady && completedResult_->speculativePrefetch,
                                        std::memory_order_release);
    completedDomainElapsedSeconds_.store(
        completedResult_.has_value() ? readPreparedDomainElapsedSeconds(completedResult_->domain) : 0.0,
        std::memory_order_release);
}

void SurfaceFlowTileCatchUpWorker::updateLatestSessionElapsedSeconds(double sessionElapsedSeconds) noexcept {
    if (!std::isfinite(sessionElapsedSeconds) || sessionElapsedSeconds < 0.0) {
        return;
    }
    latestRequestedSessionSeconds_.store(sessionElapsedSeconds, std::memory_order_release);
    if (hasCompletedResult_.load(std::memory_order_acquire)) {
        const double lagSeconds =
            sessionElapsedSeconds - completedDomainElapsedSeconds_.load(std::memory_order_acquire);
        const double wakeThresholdSeconds = completedResultIsSpeculative_.load(std::memory_order_acquire)
                                                ? proactivePrefetchKeepWarmLagSeconds
                                                : (maximumPollSynchronousTopUpSeconds + 1.0e-6);
        if (lagSeconds >= wakeThresholdSeconds) {
            const std::lock_guard lock{mutex_};
            wakeCondition_.notify_one();
        }
    }
}

void SurfaceFlowTileCatchUpWorker::requestCatchUp(std::shared_ptr<const planetRun::Snapshot> snapshot,
                                                  const WorldSurfaceFlowTileKey& tileKey,
                                                  std::optional<ArchivedSurfaceFlowDomainBundle> archivedDomain,
                                                  double targetSessionElapsedSeconds, bool speculativePrefetch) {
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
        if (speculativePrefetch && ((pendingRequest_ && !pendingRequest_->speculativePrefetch) ||
                                    (activeDomainIdentityKey_ && !activeSpeculativePrefetch_) ||
                                    (completedResult_ && !completedResult_->speculativePrefetch))) {
            return;
        }
        // Preserve work already queued, running, or completed for the same canonical domain, promoting speculative to
        // active in-place whenever the player actually crosses into that domain.
        if (pendingRequest_ && pendingRequest_->domainIdentityKey == domainIdentityKey) {
            pendingRequest_->tileKey = tileKey;
            pendingRequest_->targetSessionElapsedSeconds =
                std::max(pendingRequest_->targetSessionElapsedSeconds, safeTargetSeconds);
            if (!speculativePrefetch) {
                pendingRequest_->speculativePrefetch = false;
            }
            refreshAtomicsLocked();
            return;
        }
        if (!pendingRequest_ && activeDomainIdentityKey_ && *activeDomainIdentityKey_ == domainIdentityKey) {
            activeDesiredTileKey_ = tileKey;
            if (!speculativePrefetch) {
                activeSpeculativePrefetch_ = false;
            }
            refreshAtomicsLocked();
            return;
        }
        if (!pendingRequest_ && completedResult_ && completedResult_->domainIdentityKey == domainIdentityKey) {
            completedResult_->tileKey = tileKey;
            completedResult_->domain.activeTileKey = tileKey;
            if (!speculativePrefetch) {
                completedResult_->speculativePrefetch = false;
            }
            refreshAtomicsLocked();
            return;
        }

        const std::uint64_t nextGeneration = activeGeneration_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
        activeJobStopSource_.request_stop();
        activeDomainIdentityKey_.reset();
        activeDesiredTileKey_.reset();
        activeSpeculativePrefetch_ = false;
        completedResult_.reset();
        pendingRequest_ = PendingCatchUpRequest{
            .requestGeneration = nextGeneration,
            .snapshot = std::move(snapshot),
            .tileKey = tileKey,
            .domainIdentityKey = domainIdentityKey,
            .archivedDomain = std::move(archivedDomain),
            .targetSessionElapsedSeconds = safeTargetSeconds,
            .speculativePrefetch = speculativePrefetch,
        };
        refreshAtomicsLocked();
    }
    wakeCondition_.notify_one();
}

std::optional<CompletedSurfaceFlowDomainCatchUp> SurfaceFlowTileCatchUpWorker::takeCompletedCatchUp() {
    if (!hasCompletedResult_.load(std::memory_order_acquire) ||
        completedResultIsSpeculative_.load(std::memory_order_acquire)) {
        return std::nullopt;
    }
    const std::lock_guard lock{mutex_};
    if (!completedResult_ || completedResult_->speculativePrefetch || completedResult_->requiresBackgroundTopUp) {
        refreshAtomicsLocked();
        return std::nullopt;
    }
    const std::uint64_t latestGeneration = activeGeneration_.load(std::memory_order_acquire);
    if (completedResult_->requestGeneration != latestGeneration) {
        completedResult_.reset();
        refreshAtomicsLocked();
        return std::nullopt;
    }
    auto result = std::move(completedResult_);
    completedResult_.reset();
    refreshAtomicsLocked();
    return result;
}

std::optional<CompletedSurfaceFlowDomainCatchUp> SurfaceFlowTileCatchUpWorker::takeCompletedCatchUpForDomain(
    const WorldSurfaceFlowTileKey& domainIdentityKey, const WorldSurfaceFlowTileKey& desiredActiveTileKey) {
    if (!hasCompletedResult_.load(std::memory_order_acquire)) {
        return std::nullopt;
    }
    const std::lock_guard lock{mutex_};
    if (!completedResult_ || completedResult_->requiresBackgroundTopUp ||
        completedResult_->domainIdentityKey != domainIdentityKey) {
        return std::nullopt;
    }
    const std::uint64_t latestGeneration = activeGeneration_.load(std::memory_order_acquire);
    if (completedResult_->requestGeneration != latestGeneration) {
        completedResult_.reset();
        refreshAtomicsLocked();
        return std::nullopt;
    }
    auto result = std::move(completedResult_);
    completedResult_.reset();
    result->tileKey = desiredActiveTileKey;
    result->domain.activeTileKey = desiredActiveTileKey;
    result->speculativePrefetch = false;
    refreshAtomicsLocked();
    return result;
}

bool SurfaceFlowTileCatchUpWorker::hasReadyDomain(const WorldSurfaceFlowTileKey& domainIdentityKey) const noexcept {
    if (!hasCompletedResult_.load(std::memory_order_acquire)) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    return completedResult_.has_value() && !completedResult_->requiresBackgroundTopUp &&
           completedResult_->domainIdentityKey == domainIdentityKey &&
           completedResult_->requestGeneration == activeGeneration_.load(std::memory_order_acquire);
}

void SurfaceFlowTileCatchUpWorker::cancelIfDomainMatches(const WorldSurfaceFlowTileKey& domainIdentityKey) noexcept {
    const std::lock_guard lock{mutex_};
    bool cancelledAny = false;
    if (pendingRequest_ && pendingRequest_->domainIdentityKey == domainIdentityKey) {
        pendingRequest_.reset();
        cancelledAny = true;
    }
    if (activeDomainIdentityKey_ && *activeDomainIdentityKey_ == domainIdentityKey) {
        activeJobStopSource_.request_stop();
        activeDomainIdentityKey_.reset();
        activeDesiredTileKey_.reset();
        activeSpeculativePrefetch_ = false;
        cancelledAny = true;
    }
    if (completedResult_ && completedResult_->domainIdentityKey == domainIdentityKey) {
        completedResult_.reset();
        cancelledAny = true;
    }
    if (cancelledAny) {
        activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
        refreshAtomicsLocked();
    }
}

void SurfaceFlowTileCatchUpWorker::cancel() noexcept {
    const std::lock_guard lock{mutex_};
    activeGeneration_.fetch_add(1U, std::memory_order_acq_rel);
    activeJobStopSource_.request_stop();
    pendingRequest_.reset();
    completedResult_.reset();
    activeDomainIdentityKey_.reset();
    activeDesiredTileKey_.reset();
    activeSpeculativePrefetch_ = false;
    refreshAtomicsLocked();
}

} // namespace derivean::engine::surfaceFlowPatch
