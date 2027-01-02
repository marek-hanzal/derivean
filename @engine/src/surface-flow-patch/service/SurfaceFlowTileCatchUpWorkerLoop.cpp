#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateLocalFlowAttachmentPolicy.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PreparedSurfaceFlowDomainMetrics.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

void SurfaceFlowTileCatchUpWorker::requestPreparedDomainTopUp(const WorldSurfaceFlowTileKey& tileKey,
                                                              const WorldSurfaceFlowTileKey& domainIdentityKey,
                                                              PreparedSurfaceFlowDomain preparedDomain,
                                                              double targetSessionElapsedSeconds) {
    const double safeTargetSeconds = (std::isfinite(targetSessionElapsedSeconds) && targetSessionElapsedSeconds >= 0.0)
                                         ? targetSessionElapsedSeconds
                                         : 0.0;
    latestRequestedSessionSeconds_.store(safeTargetSeconds, std::memory_order_release);
    bool requiresBackgroundTopUp = false;
    {
        const std::lock_guard lock{mutex_};
        if (shuttingDown_) {
            return;
        }
        const std::uint64_t nextGeneration = activeGeneration_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
        activeJobStopSource_.request_stop();
        pendingRequest_.reset();
        activeDomainIdentityKey_.reset();
        activeDesiredTileKey_.reset();
        activeSpeculativePrefetch_ = false;
        preparedDomain.activeTileKey = tileKey;
        requiresBackgroundTopUp = preparedDomainHasActiveMobileTile(preparedDomain);
        completedResult_ = CompletedSurfaceFlowDomainCatchUp{
            .requestGeneration = nextGeneration,
            .tileKey = tileKey,
            .domainIdentityKey = domainIdentityKey,
            .domain = std::move(preparedDomain),
            .speculativePrefetch = false,
            .requiresBackgroundTopUp = requiresBackgroundTopUp,
        };
        refreshAtomicsLocked();
    }
    if (requiresBackgroundTopUp) {
        wakeCondition_.notify_one();
    }
}

void SurfaceFlowTileCatchUpWorker::runWorkerLoop(std::stop_token threadStopToken) {
    concurrency::applyWorkloadQualityOfService(
        concurrency::WorkloadQualityOfServiceClass::BackgroundStreamingPreparation);
    PersistentSurfaceFlowStore keepWarmScratchStore{};

    const auto shouldKeepWarmLocked = [&]() noexcept {
        if (!completedResult_ || !preparedDomainHasActiveMobileTile(completedResult_->domain)) {
            return false;
        }
        if (completedResult_->requiresBackgroundTopUp) {
            return true;
        }
        const double latestSeconds = latestRequestedSessionSeconds_.load(std::memory_order_acquire);
        const double domainSeconds = readPreparedDomainElapsedSeconds(completedResult_->domain);
        const double lagSeconds = latestSeconds - domainSeconds;
        return completedResult_->speculativePrefetch ? (lagSeconds >= proactivePrefetchKeepWarmLagSeconds)
                                                     : (lagSeconds > (maximumPollSynchronousTopUpSeconds + 1.0e-6));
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
            std::expected<PreparedSurfaceFlowDomain, std::string> prepared =
                std::unexpected(std::string("Pending catch-up build uninitialized"));
            {
                DERIVEAN_PROFILE_SCOPE("SurfaceFlowCatchUp");
                const auto utilityWorkQueueLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
                prepared = buildAndCatchUpSurfaceFlowDomainPrivately(
                    *pendingBuildRequest->snapshot, pendingBuildRequest->tileKey,
                    std::move(pendingBuildRequest->archivedDomain), pendingBuildRequest->targetSessionElapsedSeconds,
                    jobStopToken, utilityWorkQueueLease.workQueue(), &latestRequestedSessionSeconds_);
                if (prepared && preparedDomainHasActiveMobileTile(*prepared)) {
                    const double latestTargetSeconds = latestRequestedSessionSeconds_.load(std::memory_order_acquire);
                    if ((latestTargetSeconds - readPreparedDomainElapsedSeconds(*prepared)) >
                        (maximumPollSynchronousTopUpSeconds + 1.0e-6)) {
                        auto toppedUp = advancePreparedSurfaceFlowDomainPrivately(
                            *prepared, latestTargetSeconds, jobStopToken, utilityWorkQueueLease.workQueue(),
                            &latestRequestedSessionSeconds_, &keepWarmScratchStore);
                        if (!toppedUp) {
                            prepared = std::unexpected(std::move(toppedUp.error()));
                        }
                    }
                }
            }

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
                    .requiresBackgroundTopUp = false,
                };
            }
            refreshAtomicsLocked();
        } else if (keepWarmEntry) {
            std::expected<void, std::string> advanced{};
            {
                DERIVEAN_PROFILE_SCOPE("SurfaceFlowCatchUp");
                const auto utilityWorkQueueLease = workerPool::tryAcquireSharedUtilityWorkQueueLease();
                const double latestTargetSeconds = latestRequestedSessionSeconds_.load(std::memory_order_acquire);
                advanced = advancePreparedSurfaceFlowDomainPrivately(
                    keepWarmEntry->domain, latestTargetSeconds, jobStopToken, utilityWorkQueueLease.workQueue(),
                    &latestRequestedSessionSeconds_, &keepWarmScratchStore);
            }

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
                keepWarmEntry->requiresBackgroundTopUp = false;
                completedResult_ = std::move(*keepWarmEntry);
            }
            refreshAtomicsLocked();
        }
    }
}

} // namespace derivean::engine::surfaceFlowPatch
