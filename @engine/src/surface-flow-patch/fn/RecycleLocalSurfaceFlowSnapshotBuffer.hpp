#pragma once

#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstddef>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch::detail {

inline constexpr std::size_t maximumRecycledSnapshotBuffers = 8U;

// Bounded mutex-protected freelist of LocalSurfaceFlowSnapshot allocations so live 30-60 Hz wave ticks reuse
// pre-allocated cell arrays after the previous frame's shared_ptr releases instead of churning ~784 KB/tick.
struct RecycledLocalSurfaceFlowSnapshotPool {
    std::mutex poolMutex;
    std::vector<std::unique_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot>> availableSnapshots;

    RecycledLocalSurfaceFlowSnapshotPool() {
        availableSnapshots.reserve(maximumRecycledSnapshotBuffers);
    }

    [[nodiscard]] std::unique_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> acquire() {
        const std::scoped_lock lock(poolMutex);
        if (!availableSnapshots.empty()) {
            auto recycled = std::move(availableSnapshots.back());
            availableSnapshots.pop_back();
            return recycled;
        }
        return std::make_unique<surfaceExplorer::LocalSurfaceFlowSnapshot>();
    }

    void release(surfaceExplorer::LocalSurfaceFlowSnapshot* pointer) noexcept {
        if (pointer == nullptr) {
            return;
        }
        std::unique_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> owned(pointer);
        try {
            const std::scoped_lock lock(poolMutex);
            if (availableSnapshots.size() < maximumRecycledSnapshotBuffers &&
                availableSnapshots.size() < availableSnapshots.capacity()) {
                availableSnapshots.push_back(std::move(owned));
            }
        } catch (...) {
            owned.reset();
        }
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
