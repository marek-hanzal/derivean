// Cohesive background surface-flow catch-up and speculative prefetch worker (~346 lines): executes private domain
// builds, non-cancelling in-place speculative-to-active promotions, and lightweight background keep-warm ticks.
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <thread>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] bool preparedDomainHasActiveMobileTile(const PreparedSurfaceFlowDomain& domain) noexcept {
    for (const auto& tile : domain.tiles) {
        if (tile.hasActiveMobileFlow) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] double readPreparedDomainElapsedSeconds(const PreparedSurfaceFlowDomain& domain) noexcept {
    for (const auto& tile : domain.tiles) {
        if (tile.hasActiveMobileFlow) {
            return tile.localElapsedSeconds;
        }
    }
    return domain.tiles.empty() ? 0.0 : domain.tiles.front().localElapsedSeconds;
}

} // namespace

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
    hasActiveNonSpeculativeWork_.store(pendingActive || runningActive || completedActive, std::memory_order_release);
    hasInFlightWork_.store(pendingRequest_.has_value() || activeDomainIdentityKey_.has_value(),
                           std::memory_order_release);
    hasCompletedResult_.store(completedResult_.has_value(), std::memory_order_release);
    completedResultIsSpeculative_.store(completedResult_.has_value() && completedResult_->speculativePrefetch,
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
    if (hasCompletedResult_.load(std::memory_order_acquire) &&
        completedResultIsSpeculative_.load(std::memory_order_acquire) &&
        (sessionElapsedSeconds - completedDomainElapsedSeconds_.load(std::memory_order_acquire)) >=
            proactivePrefetchKeepWarmLagSeconds) {
        wakeCondition_.notify_one();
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
        if (speculativePrefetch && ((pendingRequest_ && !pendingRequest_->speculativePrefetch) ||
                                    (activeDomainIdentityKey_ && !activeSpeculativePrefetch_) ||
                                    (completedResult_ && !completedResult_->speculativePrefetch))) {
            return;
        }

        const std::uint64_t nextGeneration = activeGeneration_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
        activeJobStopSource_.request_stop();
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
    if (!completedResult_ || completedResult_->speculativePrefetch) {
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
    if (!completedResult_ || completedResult_->domainIdentityKey != domainIdentityKey) {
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
    return completedResult_.has_value() && completedResult_->domainIdentityKey == domainIdentityKey &&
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

void SurfaceFlowTileCatchUpWorker::runWorkerLoop(std::stop_token threadStopToken) {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    core::WorkQueue privateWorkQueue{std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2U, 1U, 4U)};
    PersistentSurfaceFlowStore keepWarmScratchStore{};

    const auto shouldKeepWarmLocked = [&]() noexcept {
        if (!completedResult_ || !completedResult_->speculativePrefetch ||
            !preparedDomainHasActiveMobileTile(completedResult_->domain)) {
            return false;
        }
        const double latestSeconds = latestRequestedSessionSeconds_.load(std::memory_order_acquire);
        const double domainSeconds = readPreparedDomainElapsedSeconds(completedResult_->domain);
        return (latestSeconds - domainSeconds) >= proactivePrefetchKeepWarmLagSeconds;
    };

    while (!threadStopToken.stop_requested()) {
        std::optional<PendingCatchUpRequest> pendingBuildRequest;
        std::optional<CompletedSurfaceFlowDomainCatchUp> keepWarmEntry;
        std::stop_token jobStopToken{};
        {
            std::unique_lock lock{mutex_};
            wakeCondition_.wait(lock, [&]() noexcept {
                return shuttingDown_ || threadStopToken.stop_requested() || pendingRequest_.has_value() ||
                       shouldKeepWarmLocked();
            });
            if (shuttingDown_ || threadStopToken.stop_requested()) {
                return;
            }
            if (pendingRequest_) {
                pendingBuildRequest = std::move(*pendingRequest_);
                pendingRequest_.reset();
                activeDomainIdentityKey_ = pendingBuildRequest->domainIdentityKey;
                activeDesiredTileKey_ = pendingBuildRequest->tileKey;
                activeSpeculativePrefetch_ = pendingBuildRequest->speculativePrefetch;
            } else if (shouldKeepWarmLocked()) {
                keepWarmEntry = std::move(*completedResult_);
                completedResult_.reset();
                activeDomainIdentityKey_ = keepWarmEntry->domainIdentityKey;
                activeDesiredTileKey_ = keepWarmEntry->tileKey;
                activeSpeculativePrefetch_ = keepWarmEntry->speculativePrefetch;
            } else {
                continue;
            }
            activeJobStopSource_ = std::stop_source{};
            jobStopToken = activeJobStopSource_.get_token();
            refreshAtomicsLocked();
        }

        if (pendingBuildRequest) {
            auto prepared = buildAndCatchUpSurfaceFlowDomainPrivately(
                *pendingBuildRequest->snapshot, pendingBuildRequest->tileKey,
                std::move(pendingBuildRequest->archivedDomain), pendingBuildRequest->targetSessionElapsedSeconds,
                jobStopToken, &privateWorkQueue, &latestRequestedSessionSeconds_);

            const std::lock_guard lock{mutex_};
            const WorldSurfaceFlowTileKey finalTileKey = activeDesiredTileKey_.value_or(pendingBuildRequest->tileKey);
            const bool finalSpeculative = activeSpeculativePrefetch_;
            activeDomainIdentityKey_.reset();
            activeDesiredTileKey_.reset();
            activeSpeculativePrefetch_ = false;
            const bool stillLatest = !shuttingDown_ && pendingBuildRequest->requestGeneration ==
                                                           activeGeneration_.load(std::memory_order_acquire);
            if (stillLatest && prepared) {
                prepared->activeTileKey = finalTileKey;
                completedResult_ = CompletedSurfaceFlowDomainCatchUp{
                    .requestGeneration = pendingBuildRequest->requestGeneration,
                    .tileKey = finalTileKey,
                    .domainIdentityKey = pendingBuildRequest->domainIdentityKey,
                    .domain = std::move(*prepared),
                    .speculativePrefetch = finalSpeculative,
                };
            }
            refreshAtomicsLocked();
        } else if (keepWarmEntry) {
            const double latestTargetSeconds = latestRequestedSessionSeconds_.load(std::memory_order_acquire);
            auto advanced = advancePreparedSurfaceFlowDomainPrivately(
                keepWarmEntry->domain, latestTargetSeconds, jobStopToken, &privateWorkQueue,
                &latestRequestedSessionSeconds_, &keepWarmScratchStore);

            const std::lock_guard lock{mutex_};
            const WorldSurfaceFlowTileKey finalTileKey = activeDesiredTileKey_.value_or(keepWarmEntry->tileKey);
            const bool finalSpeculative = activeSpeculativePrefetch_;
            activeDomainIdentityKey_.reset();
            activeDesiredTileKey_.reset();
            activeSpeculativePrefetch_ = false;
            const bool stillLatest =
                !shuttingDown_ && keepWarmEntry->requestGeneration == activeGeneration_.load(std::memory_order_acquire);
            if (stillLatest && advanced) {
                keepWarmEntry->tileKey = finalTileKey;
                keepWarmEntry->domain.activeTileKey = finalTileKey;
                keepWarmEntry->speculativePrefetch = finalSpeculative;
                completedResult_ = std::move(*keepWarmEntry);
            }
            refreshAtomicsLocked();
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
