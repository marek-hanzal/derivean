#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "surface-player-collision/schema/AsyncCollisionMeshTelemetry.hpp"
#include "surface-player-collision/schema/BuiltCollisionMeshShapeResult.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Background Jolt MeshShape builder that runs Surface Nets extraction (accelerating across the leased Utility
// core::WorkQueue or an explicitly bound dedicated core::WorkQueue) and JPH::MeshShapeSettings::Create() completely
// off the main thread, coalescing superseded field requests and discarding stale-generation results safely.
class AsyncCollisionMeshShapeBuilder final {
  public:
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

    // Non-blocking (< 1 us): queues field for off-thread Jolt MeshShape build, coalescing superseded pending requests.
    void enqueueField(std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept;

    // Non-blocking O(1) drain of the latest completed shape matching the current session generation.
    [[nodiscard]] std::optional<BuiltCollisionMeshShapeResult> takeLatestReadyResult() noexcept;

    // Waits for targetField's off-thread build ONLY for uncovered cold-start fallbacks; never used in steady-state!
    [[nodiscard]] std::optional<BuiltCollisionMeshShapeResult> waitForFieldBuild(
        const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) noexcept;

    [[nodiscard]] bool isFieldPendingOrInFlight(
        const std::shared_ptr<const LocalSignedDistanceCollisionField>& targetField) const noexcept;

    [[nodiscard]] std::uint64_t currentSessionGeneration() const noexcept;
    [[nodiscard]] AsyncCollisionMeshTelemetry telemetry() const noexcept;

  private:
    struct PendingBuildRequest {
        std::uint64_t sessionGeneration = 0U;
        std::uint64_t fieldRevision = 0U;
        std::shared_ptr<const LocalSignedDistanceCollisionField> field;
    };

    [[nodiscard]] bool enqueueFieldLocked(std::shared_ptr<const LocalSignedDistanceCollisionField> field) noexcept;
    void runWorkerLoop();

    // Kept FIRST so Jolt's Factory/type registry strictly outlives workerThread_ and all JPH::ShapeRefC handles.
    std::shared_ptr<jolt::JoltLibrary> joltLibrary_;
    core::WorkQueue* dedicatedWorkQueue_ = nullptr;

    mutable std::mutex mutex_;
    std::condition_variable wakeCondition_;
    std::condition_variable idleCondition_;
    bool stopRequested_ = false;
    bool buildInProgress_ = false;
    std::uint64_t currentSessionGeneration_ = 1U;
    std::optional<PendingBuildRequest> pendingRequest_;
    std::shared_ptr<const LocalSignedDistanceCollisionField> activeBuildField_;
    std::uint64_t activeBuildGeneration_ = 0U;
    std::optional<BuiltCollisionMeshShapeResult> readyResult_;
    std::uint64_t enqueuedAsyncMeshShapeBuilds_ = 0U;
    std::uint64_t completedAsyncMeshShapeBuilds_ = 0U;
    std::uint64_t discardedStaleMeshShapeBuilds_ = 0U;
    std::uint64_t coalescedPendingMeshShapeRequests_ = 0U;
    std::jthread workerThread_;
};

} // namespace derivean::engine::surfaceExplorer
