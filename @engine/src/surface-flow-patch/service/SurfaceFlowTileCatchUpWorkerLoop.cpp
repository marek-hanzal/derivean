#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include "surface-flow-patch/fn/AsynchronousSurfaceFlowTileCatchUp.hpp"
#include "surface-flow-patch/fn/EvaluateProactiveSurfaceFlowPrefetch.hpp"
#include "surface-flow-patch/fn/PreparedSurfaceFlowDomainMetrics.hpp"
#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <thread>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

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
