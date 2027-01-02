#pragma once

#include "frame-arena/schema/AggregatedFrameArenaStatistics.hpp"
#include "frame-arena/service/FrameArenaMemoryResource.hpp"
#include "frame-arena/service/LinearBumpArena.hpp"

namespace derivean::engine::frameArena {

// Returns the calling thread's per-frame linear bump arena (reset once per frame via resetCurrentThreadFrameArena).
[[nodiscard]] LinearBumpArena& acquireCurrentThreadFrameArena();

// Returns the std::pmr::memory_resource backed by the calling thread's per-frame linear bump arena.
[[nodiscard]] FrameArenaMemoryResource& acquireCurrentThreadFrameMemoryResource();

// Returns the calling thread's scope-bounded scratch linear bump arena (intended for pairing with
// ScopedFrameArenaCheckpoint on main and WorkQueue worker threads alike).
[[nodiscard]] LinearBumpArena& acquireCurrentThreadScratchArena();

// Returns the std::pmr::memory_resource backed by the calling thread's scratch linear bump arena.
[[nodiscard]] FrameArenaMemoryResource& acquireCurrentThreadScratchMemoryResource();

// Resets the calling thread's per-frame linear bump arena in O(1) without touching the heap.
void resetCurrentThreadFrameArena() noexcept;

// Aggregates live telemetry across all active thread-local frame arenas (lock-free on allocation hot paths).
[[nodiscard]] AggregatedFrameArenaStatistics collectAggregatedFrameArenaStatistics();

// Aggregates live telemetry across all active thread-local scratch arenas (lock-free on allocation hot paths).
[[nodiscard]] AggregatedFrameArenaStatistics collectAggregatedScratchArenaStatistics();

// RAII frame-boundary guard resetting the calling thread's per-frame arena on entry and exit.
class ScopedFrameArenaReset final {
  public:
    ScopedFrameArenaReset() noexcept {
        resetCurrentThreadFrameArena();
    }

    ~ScopedFrameArenaReset() noexcept {
        resetCurrentThreadFrameArena();
    }

    ScopedFrameArenaReset(const ScopedFrameArenaReset&) = delete;
    ScopedFrameArenaReset& operator=(const ScopedFrameArenaReset&) = delete;
    ScopedFrameArenaReset(ScopedFrameArenaReset&&) = delete;
    ScopedFrameArenaReset& operator=(ScopedFrameArenaReset&&) = delete;
};

} // namespace derivean::engine::frameArena
