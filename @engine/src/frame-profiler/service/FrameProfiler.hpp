#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "concurrency/service/CacheLineStripedCounter.hpp"
#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/schema/FrameAllocationCounters.hpp"
#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "frame-profiler/schema/FrameProfilerThreadSlot.hpp"
#include "frame-profiler/schema/FrameProfilerTrackedZoneState.hpp"
#include "frame-profiler/schema/FrameProfilerZoneDescriptor.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <mutex>

namespace derivean::engine::frameProfiler {

#if DERIVEAN_ENABLE_FRAME_PROFILER

// Returns monotonic steady-clock nanoseconds for low-overhead scoped zone timing (C++23 N4950, docs/credits.md).
[[nodiscard]] std::uint64_t readProfilerClockNanoseconds() noexcept;

// Zero-allocation per-frame profiler owning lock-free 128-byte-isolated thread slots, rolling percentile rings,
// allocation counters, WorkQueue utilization accumulators, and synchronized read-only snapshot publication.
class FrameProfilerSession final {
  public:
    FrameProfilerSession() noexcept = default;
    FrameProfilerSession(const FrameProfilerSession&) = delete;
    FrameProfilerSession& operator=(const FrameProfilerSession&) = delete;
    FrameProfilerSession(FrameProfilerSession&&) = delete;
    FrameProfilerSession& operator=(FrameProfilerSession&&) = delete;

    void reset() noexcept;

    void beginFrame(std::uint64_t timestampNanoseconds = 0U) noexcept;
    void endFrame(std::uint64_t timestampNanoseconds = 0U) noexcept;
    void cancelFrame() noexcept;

    void recordCpuZoneDurationNanoseconds(FrameProfilerZoneDescriptor descriptor,
                                          std::uint64_t durationNanoseconds) noexcept;
    void recordGpuZoneDurationMilliseconds(FrameProfilerZoneDescriptor descriptor,
                                           double durationMilliseconds) noexcept;

    void setWorkQueueThreadCapacity(std::uint32_t workerThreadCapacity) noexcept;
    void beginWorkQueueActivity(std::uint32_t activeThreadCount) noexcept;
    void endWorkQueueActivity(std::uint32_t activeThreadCount, std::uint64_t elapsedNanoseconds) noexcept;

    [[nodiscard]] FrameProfilerSnapshot latestSnapshot() const noexcept;
    [[nodiscard]] bool isFrameActive() const noexcept;

  private:
    alignas(concurrency::cacheLineAlignmentBytes)
        std::array<FrameProfilerThreadSlot, frameProfilerMaximumThreadSlots> threadSlots_{};
    concurrency::CacheLineStripedCounter<> workQueueActiveWorkerNanoseconds_{};
    concurrency::CacheLineStripedCounter<> workQueueCompletedBatchCount_{};
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint32_t> workQueueInFlightThreadCount_{0U};
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint32_t> workQueueThreadCapacity_{1U};

    // Main-thread frame aggregation state (fixed inline storage, zero heap allocations).
    std::uint32_t activeFrameDepth_ = 0U;
    std::uint64_t frameStartNanoseconds_ = 0U;
    FrameAllocationCounters frameStartAllocations_{};
    std::uint64_t frameStartWorkQueueNanoseconds_ = 0U;
    std::uint64_t frameStartWorkQueueBatches_ = 0U;
    std::uint64_t frameSequenceNumber_ = 0U;
    std::uint32_t frameHistoryWriteIndex_ = 0U;
    std::uint32_t frameHistorySampleCount_ = 0U;
    std::array<double, frameProfilerHistoryCapacity> frameDurationHistoryMilliseconds_{};
    std::array<std::uint64_t, frameProfilerHistoryCapacity> frameMallocCountHistory_{};
    std::uint32_t gpuZoneScratchCount_ = 0U;
    std::array<FrameProfilerZoneAccumulator, frameProfilerMaximumTrackedZones> gpuZoneScratch_{};
    std::uint32_t trackedZoneCount_ = 0U;
    std::uint32_t overflowedTrackedZoneCount_ = 0U;
    std::array<FrameProfilerTrackedZoneState, frameProfilerMaximumTrackedZones> trackedZones_{};

    mutable std::mutex snapshotMutex_{};
    FrameProfilerSnapshot publishedSnapshot_{};
};

// Returns the process-wide FrameProfilerSession singleton (zero dynamic allocation, immortal storage).
[[nodiscard]] FrameProfilerSession& globalFrameProfiler() noexcept;

inline void beginProfilerFrame() noexcept {
    globalFrameProfiler().beginFrame();
}

inline void endProfilerFrame() noexcept {
    globalFrameProfiler().endFrame();
}

inline void cancelProfilerFrame() noexcept {
    globalFrameProfiler().cancelFrame();
}

inline void recordCpuZoneDurationNanoseconds(FrameProfilerZoneDescriptor descriptor,
                                             std::uint64_t durationNanoseconds) noexcept {
    globalFrameProfiler().recordCpuZoneDurationNanoseconds(descriptor, durationNanoseconds);
}

inline void recordGpuZoneDurationMilliseconds(FrameProfilerZoneDescriptor descriptor,
                                              double durationMilliseconds) noexcept {
    globalFrameProfiler().recordGpuZoneDurationMilliseconds(descriptor, durationMilliseconds);
}

inline void setGlobalWorkQueueThreadCapacity(std::uint32_t workerThreadCapacity) noexcept {
    globalFrameProfiler().setWorkQueueThreadCapacity(workerThreadCapacity);
}

inline void beginGlobalWorkQueueActivity(std::uint32_t activeThreadCount) noexcept {
    globalFrameProfiler().beginWorkQueueActivity(activeThreadCount);
}

inline void endGlobalWorkQueueActivity(std::uint32_t activeThreadCount, std::uint64_t elapsedNanoseconds) noexcept {
    globalFrameProfiler().endWorkQueueActivity(activeThreadCount, elapsedNanoseconds);
}

[[nodiscard]] inline FrameProfilerSnapshot latestFrameProfilerSnapshot() noexcept {
    return globalFrameProfiler().latestSnapshot();
}

[[nodiscard]] inline bool isProfilerFrameActive() noexcept {
    return globalFrameProfiler().isFrameActive();
}

inline void resetGlobalFrameProfiler() noexcept {
    globalFrameProfiler().reset();
}

#else

[[nodiscard]] constexpr std::uint64_t readProfilerClockNanoseconds() noexcept {
    return 0U;
}

inline void beginProfilerFrame() noexcept {
}

inline void endProfilerFrame() noexcept {
}

inline void cancelProfilerFrame() noexcept {
}

inline void recordCpuZoneDurationNanoseconds(FrameProfilerZoneDescriptor, std::uint64_t) noexcept {
}

inline void recordGpuZoneDurationMilliseconds(FrameProfilerZoneDescriptor, double) noexcept {
}

inline void setGlobalWorkQueueThreadCapacity(std::uint32_t) noexcept {
}

inline void beginGlobalWorkQueueActivity(std::uint32_t) noexcept {
}

inline void endGlobalWorkQueueActivity(std::uint32_t, std::uint64_t) noexcept {
}

[[nodiscard]] constexpr FrameProfilerSnapshot latestFrameProfilerSnapshot() noexcept {
    return FrameProfilerSnapshot{.compileTimeEnabled = false};
}

[[nodiscard]] constexpr bool isProfilerFrameActive() noexcept {
    return false;
}

inline void resetGlobalFrameProfiler() noexcept {
}

#endif

} // namespace derivean::engine::frameProfiler
