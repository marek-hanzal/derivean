#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/service/SingleProducerSingleConsumerRingBuffer.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "surface-player-collision/schema/AsyncCollisionMeshTelemetry.hpp"
#include "surface-player-collision/schema/BuiltCollisionMeshShapeResult.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Lock-free SPSC-backed Performance-core Jolt MeshShape builder: runs Surface Nets extraction (accelerating across
// the leased Performance-core WorkQueue or an explicitly bound dedicated WorkQueue) and
// JPH::MeshShapeSettings::Create() completely off the main thread, coalescing superseded field requests and discarding
// stale-generation results safely without mutex acquisition on steady-state enqueue, poll, or telemetry reads.
class alignas(concurrency::cacheLineAlignmentBytes) AsyncCollisionMeshShapeBuilder final {
  public:
    static constexpr std::size_t pendingRequestQueueCapacity = 256U;
    static constexpr std::size_t completedResultsQueueCapacity = 64U;

    explicit AsyncCollisionMeshShapeBuilder(std::shared_ptr<jolt::JoltLibrary> joltLibrary = {},
                                            core::WorkQueue* dedicatedWorkQueue = nullptr);
    ~AsyncCollisionMeshShapeBuilder();

    AsyncCollisionMeshShapeBuilder(const AsyncCollisionMeshShapeBuilder&) = delete;
    AsyncCollisionMeshShapeBuilder& operator=(const AsyncCollisionMeshShapeBuilder&) = delete;
    AsyncCollisionMeshShapeBuilder(AsyncCollisionMeshShapeBuilder&&) = delete;
    AsyncCollisionMeshShapeBuilder& operator=(AsyncCollisionMeshShapeBuilder&&) = delete;

    // Joins the background thread and releases all queued/completed JPH::ShapeRefC handles before Jolt teardown.
    void shutdown() noexcept;

    // Advances session generation so any in-flight or queued builds from prior locations/sessions are discarded.
    [[nodiscard]] std::uint64_t invalidateSession() noexcept;

    // Lock-free (< 1 us): queues field for off-thread Jolt MeshShape build on Performance cores.
    void enqueueField(std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept;

    // Lock-free O(1) drain of the latest completed shape matching the current session generation.
    [[nodiscard]] std::optional<BuiltCollisionMeshShapeResult> takeLatestReadyResult() noexcept;

    // Waits for targetField's off-thread build ONLY for uncovered cold-start fallbacks; never used in steady-state!
    [[nodiscard]] std::optional<BuiltCollisionMeshShapeResult> waitForFieldBuild(
        const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) noexcept;

    [[nodiscard]] bool isFieldPendingOrInFlight(
        const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) const noexcept;

    [[nodiscard]] std::uint64_t currentSessionGeneration() const noexcept;
    [[nodiscard]] AsyncCollisionMeshTelemetry telemetry() const noexcept;
    [[nodiscard]] bool workerRoutedToPerformanceCore() const noexcept;

  private:
    struct PendingBuildRequest {
        std::uint64_t sessionGeneration = 0U;
        std::uint64_t fieldRevision = 0U;
        std::shared_ptr<const LocalSignedDistanceCollisionField> field;
    };

    void drainCompletedResultsToCache() noexcept;
    [[nodiscard]] bool ensureWorkerStarted() noexcept;
    [[nodiscard]] bool enqueueFieldInternal(std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept;
    void runWorkerLoop();

    // Kept FIRST so Jolt's Factory/type registry strictly outlives workerThread_ and all JPH::ShapeRefC handles.
    std::shared_ptr<jolt::JoltLibrary> joltLibrary_;
    core::WorkQueue* dedicatedWorkQueue_ = nullptr;

    concurrency::SingleProducerSingleConsumerRingBuffer<PendingBuildRequest> pendingRequestQueue_{
        pendingRequestQueueCapacity};
    concurrency::SingleProducerSingleConsumerRingBuffer<BuiltCollisionMeshShapeResult> completedResultsQueue_{
        completedResultsQueueCapacity};

    // Main-thread producer/consumer state isolated on its own 128-byte Apple Silicon cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> currentSessionGeneration_{1U};
    std::atomic<bool> stopRequested_{false};
    std::atomic<std::uint64_t> enqueuedAsyncMeshShapeBuilds_{0U};
    std::atomic<std::uint64_t> mainThreadDiscardedStaleBuilds_{0U};
    std::atomic<std::uint64_t> mainThreadCoalescedRequests_{0U};
    std::shared_ptr<const LocalSignedDistanceCollisionField> lastEnqueuedField_{};
    std::uint64_t lastEnqueuedGeneration_ = 0U;
    std::optional<BuiltCollisionMeshShapeResult> cachedLatestReadyResult_{};

    // Wake and in-flight work accounting isolated on its own 128-byte cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> wakeSignal_{0U};
    std::atomic<std::uint64_t> outstandingWorkCount_{0U};
    std::atomic<bool> hasOverflowRequest_{false};

    // Worker-owned completion, active-build identity, and telemetry counters on their own 128-byte cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> completedAsyncMeshShapeBuilds_{0U};
    std::atomic<std::uint64_t> workerDiscardedStaleBuilds_{0U};
    std::atomic<std::uint64_t> workerCoalescedRequests_{0U};
    std::atomic<std::uint64_t> completionSignal_{0U};
    std::atomic<const LocalSignedDistanceCollisionField*> activeBuildFieldPointer_{nullptr};
    std::atomic<std::uint64_t> activeBuildGeneration_{0U};
    std::atomic<bool> workerRoutedToPerformanceCore_{false};

    // Cold overflow slot touched ONLY if >255 unconsumed requests burst within a single build interval.
    alignas(concurrency::cacheLineAlignmentBytes) std::mutex overflowMutex_{};
    std::optional<PendingBuildRequest> overflowPendingRequest_{};

    std::jthread workerThread_;
};

} // namespace derivean::engine::surfaceExplorer
