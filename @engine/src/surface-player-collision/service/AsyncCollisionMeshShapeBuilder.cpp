// Cohesive lock-free SPSC off-thread Jolt MeshShape builder service (350 lines): routes Surface Nets extraction to
// Performance cores, decouples request/result queues on 128-byte cache lines, coalesces bursts, and guards Jolt life.
#include "surface-player-collision/service/AsyncCollisionMeshShapeBuilder.hpp"

#include "concurrency/fn/WorkloadQualityOfServiceRouting.hpp"
#include "frame-profiler/service/ScopedFrameProfilerZone.hpp"
#include "threading/schema/ThreadQualityOfService.hpp"
#include "worker-pool/service/SharedUtilityWorkQueue.hpp"

#include <cstdio>
#include <exception>
#include <utility>

namespace derivean::engine::surfaceExplorer {

AsyncCollisionMeshShapeBuilder::AsyncCollisionMeshShapeBuilder(std::shared_ptr<jolt::JoltLibrary> joltLibrary,
                                                               core::WorkQueue* dedicatedWorkQueue)
    : joltLibrary_(joltLibrary ? std::move(joltLibrary) : jolt::acquireSharedJoltLibrary()),
      dedicatedWorkQueue_(dedicatedWorkQueue) {
}

AsyncCollisionMeshShapeBuilder::~AsyncCollisionMeshShapeBuilder() {
    shutdown();
}

void AsyncCollisionMeshShapeBuilder::drainCompletedResultsToCache() noexcept {
    const std::uint64_t expectedGeneration = currentSessionGeneration_.load(std::memory_order_acquire);
    if (cachedLatestReadyResult_.has_value() && cachedLatestReadyResult_->sessionGeneration != expectedGeneration) {
        cachedLatestReadyResult_.reset();
        mainThreadDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
    }
    while (auto completed = completedResultsQueue_.tryPop()) {
        if (completed->sessionGeneration != expectedGeneration) {
            mainThreadDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
            continue;
        }
        cachedLatestReadyResult_ = std::move(*completed);
    }
}

bool AsyncCollisionMeshShapeBuilder::ensureWorkerStarted() noexcept {
    if (workerThread_.joinable()) {
        return true;
    }
    try {
        workerThread_ = std::jthread([this]() {
            runWorkerLoop();
        });
        return true;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "[surface-collision] Failed starting async MeshShape worker: %s\n", error.what());
        return false;
    }
}

void AsyncCollisionMeshShapeBuilder::shutdown() noexcept {
    stopRequested_.store(true, std::memory_order_seq_cst);
    currentSessionGeneration_.fetch_add(1U, std::memory_order_acq_rel);
    wakeSignal_.fetch_add(1U, std::memory_order_seq_cst);
    wakeSignal_.notify_all();
    completionSignal_.fetch_add(1U, std::memory_order_seq_cst);
    completionSignal_.notify_all();
    if (workerThread_.joinable()) {
        workerThread_.join();
    }
    while (auto discardedPending = pendingRequestQueue_.tryPop()) {
        static_cast<void>(discardedPending);
    }
    while (auto discardedCompleted = completedResultsQueue_.tryPop()) {
        static_cast<void>(discardedCompleted);
    }
    {
        const std::lock_guard lock(overflowMutex_);
        overflowPendingRequest_.reset();
        hasOverflowRequest_.store(false, std::memory_order_release);
    }
    cachedLatestReadyResult_.reset();
    lastEnqueuedField_.reset();
    lastEnqueuedGeneration_ = 0U;
    outstandingWorkCount_.store(0U, std::memory_order_release);
}

std::uint64_t AsyncCollisionMeshShapeBuilder::invalidateSession() noexcept {
    drainCompletedResultsToCache();
    const std::uint64_t nextGeneration = currentSessionGeneration_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
    if (cachedLatestReadyResult_.has_value()) {
        cachedLatestReadyResult_.reset();
        mainThreadDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
    }
    lastEnqueuedField_.reset();
    lastEnqueuedGeneration_ = 0U;
    completionSignal_.fetch_add(1U, std::memory_order_seq_cst);
    completionSignal_.notify_all();
    return nextGeneration;
}

bool AsyncCollisionMeshShapeBuilder::enqueueFieldInternal(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    if (stopRequested_.load(std::memory_order_acquire) || !field || !field->isReady()) {
        return false;
    }
    drainCompletedResultsToCache();
    const std::uint64_t generation = currentSessionGeneration_.load(std::memory_order_acquire);
    if (activeBuildGeneration_.load(std::memory_order_acquire) == generation &&
        activeBuildFieldPointer_.load(std::memory_order_acquire) == field.get()) {
        return false;
    }
    if (lastEnqueuedGeneration_ == generation && lastEnqueuedField_ == field &&
        outstandingWorkCount_.load(std::memory_order_acquire) > 0U) {
        return false;
    }
    if (cachedLatestReadyResult_.has_value() && cachedLatestReadyResult_->sessionGeneration == generation &&
        cachedLatestReadyResult_->field == field && cachedLatestReadyResult_->fieldRevision == field->fieldRevision) {
        return false;
    }
    if (!ensureWorkerStarted()) {
        return false;
    }

    PendingBuildRequest request{
        .sessionGeneration = generation,
        .fieldRevision = field->fieldRevision,
        .field = field,
    };
    // Publish outstandingWorkCount_ BEFORE enqueueing so asyncBuildInFlight never flickers false prematurely.
    outstandingWorkCount_.fetch_add(1U, std::memory_order_seq_cst);
    if (!pendingRequestQueue_.tryPushMoveOnSuccess(request)) {
        const std::lock_guard lock(overflowMutex_);
        if (overflowPendingRequest_.has_value()) {
            mainThreadCoalescedRequests_.fetch_add(1U, std::memory_order_relaxed);
            outstandingWorkCount_.fetch_sub(1U, std::memory_order_release);
        }
        overflowPendingRequest_ = std::move(request);
        hasOverflowRequest_.store(true, std::memory_order_release);
    }
    lastEnqueuedField_ = std::move(field);
    lastEnqueuedGeneration_ = generation;
    enqueuedAsyncMeshShapeBuilds_.fetch_add(1U, std::memory_order_relaxed);
    wakeSignal_.fetch_add(1U, std::memory_order_seq_cst);
    wakeSignal_.notify_one();
    return true;
}

void AsyncCollisionMeshShapeBuilder::enqueueField(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    static_cast<void>(enqueueFieldInternal(std::move(field)));
}

std::optional<BuiltCollisionMeshShapeResult> AsyncCollisionMeshShapeBuilder::takeLatestReadyResult() noexcept {
    drainCompletedResultsToCache();
    if (!cachedLatestReadyResult_.has_value()) {
        return std::nullopt;
    }
    std::optional<BuiltCollisionMeshShapeResult> ready = std::move(cachedLatestReadyResult_);
    cachedLatestReadyResult_.reset();
    return ready;
}

std::optional<BuiltCollisionMeshShapeResult> AsyncCollisionMeshShapeBuilder::waitForFieldBuild(
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) noexcept {
    if (!targetField || !targetField->isReady() || stopRequested_.load(std::memory_order_acquire)) {
        return std::nullopt;
    }
    const std::uint64_t expectedGeneration = currentSessionGeneration_.load(std::memory_order_acquire);
    const auto matchesTargetReady = [&]() noexcept -> bool {
        return cachedLatestReadyResult_.has_value() &&
               cachedLatestReadyResult_->sessionGeneration == expectedGeneration &&
               cachedLatestReadyResult_->field == targetField &&
               cachedLatestReadyResult_->fieldRevision == targetField->fieldRevision;
    };

    drainCompletedResultsToCache();
    if (matchesTargetReady()) {
        std::optional<BuiltCollisionMeshShapeResult> matched = std::move(cachedLatestReadyResult_);
        cachedLatestReadyResult_.reset();
        return matched;
    }
    if (!isFieldPendingOrInFlight(targetField)) {
        static_cast<void>(enqueueFieldInternal(targetField));
    }

    for (;;) {
        const std::uint64_t completionSnapshot = completionSignal_.load(std::memory_order_seq_cst);
        drainCompletedResultsToCache();
        if (matchesTargetReady()) {
            std::optional<BuiltCollisionMeshShapeResult> matched = std::move(cachedLatestReadyResult_);
            cachedLatestReadyResult_.reset();
            return matched;
        }
        if (stopRequested_.load(std::memory_order_seq_cst) ||
            currentSessionGeneration_.load(std::memory_order_acquire) != expectedGeneration ||
            outstandingWorkCount_.load(std::memory_order_seq_cst) == 0U) {
            return std::nullopt;
        }
        completionSignal_.wait(completionSnapshot, std::memory_order_acquire);
    }
}

bool AsyncCollisionMeshShapeBuilder::isFieldPendingOrInFlight(
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) const noexcept {
    if (!targetField) {
        return false;
    }
    const std::uint64_t generation = currentSessionGeneration_.load(std::memory_order_acquire);
    if (activeBuildGeneration_.load(std::memory_order_acquire) == generation &&
        activeBuildFieldPointer_.load(std::memory_order_acquire) == targetField.get()) {
        return true;
    }
    return lastEnqueuedGeneration_ == generation && lastEnqueuedField_ == targetField &&
           outstandingWorkCount_.load(std::memory_order_acquire) > 0U;
}

std::uint64_t AsyncCollisionMeshShapeBuilder::currentSessionGeneration() const noexcept {
    return currentSessionGeneration_.load(std::memory_order_acquire);
}

AsyncCollisionMeshTelemetry AsyncCollisionMeshShapeBuilder::telemetry() const noexcept {
    return AsyncCollisionMeshTelemetry{
        .enqueuedAsyncMeshShapeBuilds = enqueuedAsyncMeshShapeBuilds_.load(std::memory_order_relaxed),
        .completedAsyncMeshShapeBuilds = completedAsyncMeshShapeBuilds_.load(std::memory_order_acquire),
        .discardedStaleMeshShapeBuilds = mainThreadDiscardedStaleBuilds_.load(std::memory_order_relaxed) +
                                         workerDiscardedStaleBuilds_.load(std::memory_order_acquire),
        .coalescedPendingMeshShapeRequests = mainThreadCoalescedRequests_.load(std::memory_order_relaxed) +
                                             workerCoalescedRequests_.load(std::memory_order_acquire),
        .asyncBuildInFlight = outstandingWorkCount_.load(std::memory_order_acquire) > 0U,
    };
}

bool AsyncCollisionMeshShapeBuilder::workerRoutedToPerformanceCore() const noexcept {
    return workerRoutedToPerformanceCore_.load(std::memory_order_acquire);
}

void AsyncCollisionMeshShapeBuilder::runWorkerLoop() {
    concurrency::applyWorkloadQualityOfService(concurrency::WorkloadQualityOfServiceClass::ForegroundCollisionPhysics);
    const auto activeQuality = concurrency::queryCurrentThreadQualityOfService();
    const bool routedToPerformance =
        !activeQuality.has_value() || *activeQuality == core::threading::ThreadQualityOfService::PerformanceCore;
    workerRoutedToPerformanceCore_.store(routedToPerformance, std::memory_order_release);

    for (;;) {
        const std::uint64_t wakeSnapshot = wakeSignal_.load(std::memory_order_seq_cst);
        if (stopRequested_.load(std::memory_order_seq_cst)) {
            return;
        }

        std::optional<PendingBuildRequest> latestRequest;
        std::uint64_t drainedCount = 0U;
        const auto absorbCandidate = [&](PendingBuildRequest&& candidate) noexcept {
            ++drainedCount;
            const std::uint64_t generation = currentSessionGeneration_.load(std::memory_order_acquire);
            if (candidate.sessionGeneration != generation) {
                workerDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
                return;
            }
            if (latestRequest.has_value()) {
                workerCoalescedRequests_.fetch_add(1U, std::memory_order_relaxed);
            }
            latestRequest = std::move(candidate);
        };

        while (auto queued = pendingRequestQueue_.tryPop()) {
            absorbCandidate(std::move(*queued));
        }
        if (hasOverflowRequest_.load(std::memory_order_acquire)) {
            std::optional<PendingBuildRequest> overflow;
            {
                const std::lock_guard lock(overflowMutex_);
                overflow = std::move(overflowPendingRequest_);
                overflowPendingRequest_.reset();
                hasOverflowRequest_.store(false, std::memory_order_release);
            }
            if (overflow.has_value()) {
                absorbCandidate(std::move(*overflow));
            }
        }

        if (drainedCount == 0U) {
            if (stopRequested_.load(std::memory_order_seq_cst)) {
                return;
            }
            wakeSignal_.wait(wakeSnapshot, std::memory_order_acquire);
            continue;
        }

        if (!latestRequest.has_value()) {
            outstandingWorkCount_.fetch_sub(drainedCount, std::memory_order_seq_cst);
            completionSignal_.fetch_add(1U, std::memory_order_seq_cst);
            completionSignal_.notify_all();
            continue;
        }

        activeBuildGeneration_.store(latestRequest->sessionGeneration, std::memory_order_release);
        activeBuildFieldPointer_.store(latestRequest->field.get(), std::memory_order_release);

        ExtractedCollisionShapeSummary extracted{};
        try {
            DERIVEAN_PROFILE_SCOPE("AsyncCollisionShapeBuild");
            if (dedicatedWorkQueue_ != nullptr) {
                extracted = buildSurfaceNetsCollisionShape(*latestRequest->field, dedicatedWorkQueue_);
            } else {
                const workerPool::SharedWorkQueueLease performanceLease =
                    workerPool::tryAcquireSharedPerformanceWorkQueueLease();
                extracted = buildSurfaceNetsCollisionShape(*latestRequest->field, performanceLease.workQueue());
            }
        } catch (const std::exception& error) {
            std::fprintf(stderr, "[surface-collision] Off-thread Jolt MeshShape build failed: %s\n", error.what());
            extracted = {};
        }

        activeBuildFieldPointer_.store(nullptr, std::memory_order_release);
        activeBuildGeneration_.store(0U, std::memory_order_release);

        const bool isStale =
            stopRequested_.load(std::memory_order_acquire) ||
            latestRequest->sessionGeneration != currentSessionGeneration_.load(std::memory_order_acquire);
        if (isStale) {
            workerDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
            extracted = {};
        } else {
            BuiltCollisionMeshShapeResult builtResult{
                .sessionGeneration = latestRequest->sessionGeneration,
                .fieldRevision = latestRequest->fieldRevision,
                .field = std::move(latestRequest->field),
                .extractedShape = std::move(extracted),
            };
            bool published = false;
            while (!published) {
                if (completedResultsQueue_.tryPushMoveOnSuccess(builtResult)) {
                    published = true;
                    break;
                }
                if (stopRequested_.load(std::memory_order_acquire) ||
                    builtResult.sessionGeneration != currentSessionGeneration_.load(std::memory_order_acquire)) {
                    workerDiscardedStaleBuilds_.fetch_add(1U, std::memory_order_relaxed);
                    break;
                }
                std::this_thread::yield();
            }
            if (published) {
                completedAsyncMeshShapeBuilds_.fetch_add(1U, std::memory_order_release);
            }
        }

        // Release outstandingWorkCount_ strictly AFTER publishing into completedResultsQueue_ so polling threads
        // observing asyncBuildInFlight == false are guaranteed to see the completed result immediately.
        outstandingWorkCount_.fetch_sub(drainedCount, std::memory_order_seq_cst);
        completionSignal_.fetch_add(1U, std::memory_order_seq_cst);
        completionSignal_.notify_all();
    }
}

} // namespace derivean::engine::surfaceExplorer
