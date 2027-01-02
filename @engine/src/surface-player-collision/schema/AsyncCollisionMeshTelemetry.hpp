#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Lightweight telemetry for off-thread Jolt MeshShape extraction and O(1) SlotMap body swaps.
struct AsyncCollisionMeshTelemetry {
    std::uint64_t enqueuedAsyncMeshShapeBuilds = 0U;
    std::uint64_t completedAsyncMeshShapeBuilds = 0U;
    std::uint64_t swappedAsyncMeshShapeBodies = 0U;
    std::uint64_t discardedStaleMeshShapeBuilds = 0U;
    std::uint64_t coalescedPendingMeshShapeRequests = 0U;
    std::uint64_t synchronousColdStartWaitCount = 0U;
    std::uint64_t deferredSwapWhileBuildingCount = 0U;
    bool asyncBuildInFlight = false;
};

} // namespace derivean::engine::surfaceExplorer
