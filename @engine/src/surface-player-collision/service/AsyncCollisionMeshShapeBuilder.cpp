// Cohesive off-thread Jolt MeshShape builder service (288 lines): owns one Utility worker thread, generation counter,
// latest-pending request coalescing, single-slot ready handoff, and JoltLibrary lifetime guard for race-free teardown.
#include "surface-player-collision/service/AsyncCollisionMeshShapeBuilder.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"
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

void AsyncCollisionMeshShapeBuilder::shutdown() noexcept {
    std::optional<BuiltCollisionMeshShapeResult> retiredResult;
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (stopRequested_ && !workerThread_.joinable()) {
            readyResult_.reset();
            pendingRequest_.reset();
            activeBuildField_.reset();
            return;
        }
        stopRequested_ = true;
        ++currentSessionGeneration_;
        pendingRequest_.reset();
        retiredResult = std::move(readyResult_);
        readyResult_.reset();
    }
    wakeCondition_.notify_all();
    idleCondition_.notify_all();
    if (workerThread_.joinable()) {
        workerThread_.join();
    }
    retiredResult.reset();
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        readyResult_.reset();
        activeBuildField_.reset();
    }
}

std::uint64_t AsyncCollisionMeshShapeBuilder::invalidateSession() noexcept {
    std::optional<BuiltCollisionMeshShapeResult> retiredResult;
    std::uint64_t nextGeneration = 0U;
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        ++currentSessionGeneration_;
        nextGeneration = currentSessionGeneration_;
        if (pendingRequest_.has_value()) {
            ++discardedStaleMeshShapeBuilds_;
            pendingRequest_.reset();
        }
        if (readyResult_.has_value()) {
            ++discardedStaleMeshShapeBuilds_;
            retiredResult = std::move(readyResult_);
            readyResult_.reset();
        }
    }
    idleCondition_.notify_all();
    return nextGeneration;
}

bool AsyncCollisionMeshShapeBuilder::enqueueFieldLocked(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    if (stopRequested_ || !field || !field->isReady()) {
        return false;
    }
    const std::uint64_t generation = currentSessionGeneration_;
    if (buildInProgress_ && activeBuildGeneration_ == generation && activeBuildField_ == field) {
        return false;
    }
    if (pendingRequest_.has_value() && pendingRequest_->sessionGeneration == generation &&
        pendingRequest_->field == field) {
        return false;
    }
    if (readyResult_.has_value() && readyResult_->sessionGeneration == generation && readyResult_->field == field &&
        readyResult_->fieldRevision == field->fieldRevision) {
        return false;
    }
    if (!workerThread_.joinable()) {
        try {
            workerThread_ = std::jthread([this]() {
                runWorkerLoop();
            });
        } catch (const std::exception& error) {
            std::fprintf(stderr, "[surface-collision] Failed starting async MeshShape worker: %s\n", error.what());
            return false;
        }
    }
    if (pendingRequest_.has_value()) {
        ++coalescedPendingMeshShapeRequests_;
    }
    pendingRequest_ = PendingBuildRequest{
        .sessionGeneration = generation,
        .fieldRevision = field->fieldRevision,
        .field = std::move(field),
    };
    ++enqueuedAsyncMeshShapeBuilds_;
    return true;
}

void AsyncCollisionMeshShapeBuilder::enqueueField(
    std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept {
    bool queued = false;
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        queued = enqueueFieldLocked(std::move(field));
    }
    if (queued) {
        wakeCondition_.notify_one();
    }
}

std::optional<BuiltCollisionMeshShapeResult> AsyncCollisionMeshShapeBuilder::takeLatestReadyResult() noexcept {
    std::optional<BuiltCollisionMeshShapeResult> candidate;
    bool staleDiscarded = false;
    {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (!readyResult_.has_value()) {
            return std::nullopt;
        }
        candidate = std::move(readyResult_);
        readyResult_.reset();
        if (candidate->sessionGeneration != currentSessionGeneration_) {
            ++discardedStaleMeshShapeBuilds_;
            staleDiscarded = true;
        }
    }
    if (staleDiscarded) {
        return std::nullopt;
    }
    return candidate;
}

std::optional<BuiltCollisionMeshShapeResult> AsyncCollisionMeshShapeBuilder::waitForFieldBuild(
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) noexcept {
    if (!targetField || !targetField->isReady()) {
        return std::nullopt;
    }
    std::unique_lock<std::mutex> lock(mutex_);
    if (stopRequested_) {
        return std::nullopt;
    }
    const std::uint64_t expectedGeneration = currentSessionGeneration_;
    const auto matchesTargetReady = [&]() noexcept -> bool {
        return readyResult_.has_value() && readyResult_->sessionGeneration == expectedGeneration &&
               readyResult_->field == targetField && readyResult_->fieldRevision == targetField->fieldRevision;
    };
    if (matchesTargetReady()) {
        std::optional<BuiltCollisionMeshShapeResult> matched = std::move(readyResult_);
        readyResult_.reset();
        return matched;
    }

    const bool currentlyBuildingTarget =
        buildInProgress_ && activeBuildGeneration_ == expectedGeneration && activeBuildField_ == targetField;
    const bool alreadyPendingTarget = pendingRequest_.has_value() &&
                                      pendingRequest_->sessionGeneration == expectedGeneration &&
                                      pendingRequest_->field == targetField;
    if (!currentlyBuildingTarget && !alreadyPendingTarget) {
        if (enqueueFieldLocked(targetField)) {
            lock.unlock();
            wakeCondition_.notify_one();
            lock.lock();
        }
    }

    idleCondition_.wait(lock, [&]() noexcept {
        if (stopRequested_ || currentSessionGeneration_ != expectedGeneration || matchesTargetReady()) {
            return true;
        }
        const bool stillActive =
            buildInProgress_ && activeBuildGeneration_ == expectedGeneration && activeBuildField_ == targetField;
        const bool stillPending = pendingRequest_.has_value() &&
                                  pendingRequest_->sessionGeneration == expectedGeneration &&
                                  pendingRequest_->field == targetField;
        return !stillActive && !stillPending;
    });
    if (!matchesTargetReady()) {
        return std::nullopt;
    }
    std::optional<BuiltCollisionMeshShapeResult> matched = std::move(readyResult_);
    readyResult_.reset();
    return matched;
}

bool AsyncCollisionMeshShapeBuilder::isFieldPendingOrInFlight(
    const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) const noexcept {
    if (!targetField) {
        return false;
    }
    const std::lock_guard<std::mutex> lock(mutex_);
    if (buildInProgress_ && activeBuildGeneration_ == currentSessionGeneration_ && activeBuildField_ == targetField) {
        return true;
    }
    return pendingRequest_.has_value() && pendingRequest_->sessionGeneration == currentSessionGeneration_ &&
           pendingRequest_->field == targetField;
}

std::uint64_t AsyncCollisionMeshShapeBuilder::currentSessionGeneration() const noexcept {
    const std::lock_guard<std::mutex> lock(mutex_);
    return currentSessionGeneration_;
}

AsyncCollisionMeshTelemetry AsyncCollisionMeshShapeBuilder::telemetry() const noexcept {
    const std::lock_guard<std::mutex> lock(mutex_);
    return AsyncCollisionMeshTelemetry{
        .enqueuedAsyncMeshShapeBuilds = enqueuedAsyncMeshShapeBuilds_,
        .completedAsyncMeshShapeBuilds = completedAsyncMeshShapeBuilds_,
        .discardedStaleMeshShapeBuilds = discardedStaleMeshShapeBuilds_,
        .coalescedPendingMeshShapeRequests = coalescedPendingMeshShapeRequests_,
        .asyncBuildInFlight = buildInProgress_ || pendingRequest_.has_value(),
    };
}

void AsyncCollisionMeshShapeBuilder::runWorkerLoop() {
    core::threading::applyCurrentThreadQualityOfService(core::threading::ThreadQualityOfService::Utility);
    for (;;) {
        PendingBuildRequest request{};
        {
            std::unique_lock<std::mutex> lock(mutex_);
            wakeCondition_.wait(lock, [&]() noexcept {
                return stopRequested_ || pendingRequest_.has_value();
            });
            if (stopRequested_) {
                return;
            }
            request = std::move(*pendingRequest_);
            pendingRequest_.reset();
            buildInProgress_ = true;
            activeBuildGeneration_ = request.sessionGeneration;
            activeBuildField_ = request.field;
        }

        ExtractedCollisionShapeSummary extracted{};
        try {
            if (dedicatedWorkQueue_ != nullptr) {
                extracted = buildSurfaceNetsCollisionShape(*request.field, dedicatedWorkQueue_);
            } else {
                const workerPool::SharedUtilityWorkQueueLease utilityLease =
                    workerPool::tryAcquireSharedUtilityWorkQueueLease();
                extracted = buildSurfaceNetsCollisionShape(*request.field, utilityLease.workQueue());
            }
        } catch (const std::exception& error) {
            std::fprintf(stderr, "[surface-collision] Off-thread Jolt MeshShape build failed: %s\n", error.what());
            extracted = {};
        }

        std::optional<BuiltCollisionMeshShapeResult> retiredResult;
        ExtractedCollisionShapeSummary discardedShape{};
        {
            const std::lock_guard<std::mutex> lock(mutex_);
            buildInProgress_ = false;
            activeBuildField_.reset();
            if (stopRequested_ || request.sessionGeneration != currentSessionGeneration_) {
                ++discardedStaleMeshShapeBuilds_;
                discardedShape = std::move(extracted);
            } else {
                ++completedAsyncMeshShapeBuilds_;
                retiredResult = std::move(readyResult_);
                readyResult_ = BuiltCollisionMeshShapeResult{
                    .sessionGeneration = request.sessionGeneration,
                    .fieldRevision = request.fieldRevision,
                    .field = std::move(request.field),
                    .extractedShape = std::move(extracted),
                };
            }
        }
        // Destroy any superseded or stale JPH::ShapeRefC handles off-lock on the worker thread.
        discardedShape = {};
        retiredResult.reset();
        idleCondition_.notify_all();
    }
}

} // namespace derivean::engine::surfaceExplorer
