#pragma once

#include "concurrency/service/BoundedLockFreeObjectPool.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstddef>
#include <memory>

namespace derivean::engine::surfaceFlowPatch::detail {

inline constexpr std::size_t maximumRecycledSnapshotBuffers = 8U;

// Bounded lock-free MPSC freelist of LocalSurfaceFlowSnapshot allocations so live 30-60 Hz wave ticks reuse
// pre-allocated cell arrays after the previous frame's shared_ptr releases from any thread without mutex contention
// or ~784 KB/tick allocation churn.
struct RecycledLocalSurfaceFlowSnapshotPool {
    concurrency::BoundedLockFreeObjectPool<surfaceExplorer::LocalSurfaceFlowSnapshot> availableSnapshots{
        maximumRecycledSnapshotBuffers};

    [[nodiscard]] std::unique_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> acquire() {
        if (auto recycled = availableSnapshots.tryAcquire()) {
            return recycled;
        }
        return std::make_unique<surfaceExplorer::LocalSurfaceFlowSnapshot>();
    }

    void release(surfaceExplorer::LocalSurfaceFlowSnapshot* pointer) noexcept {
        if (pointer == nullptr) {
            return;
        }
        availableSnapshots.release(std::unique_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot>(pointer));
    }
};

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> acquireRecycledSurfaceFlowSnapshot() {
    static const auto pool = std::make_shared<RecycledLocalSurfaceFlowSnapshotPool>();
    auto rawSnapshot = pool->acquire();
    return std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot>(
        rawSnapshot.release(), [sharedPool = pool](surfaceExplorer::LocalSurfaceFlowSnapshot* pointer) noexcept {
            sharedPool->release(pointer);
        });
}

} // namespace derivean::engine::surfaceFlowPatch::detail
