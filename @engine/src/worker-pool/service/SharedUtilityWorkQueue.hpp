#pragma once

#include "frame-profiler/constant/FrameProfilerConstants.hpp"
#include "frame-profiler/service/FrameProfiler.hpp"

#include <cstdint>
#include <mutex>
#include <utility>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::workerPool {

// Exclusive non-blocking RAII lease on a process-wide QoS-routed WorkQueue. Guarantees WorkQueue's
// single-active-batch contract across concurrent coordinators; when contended, workQueue() returns nullptr
// so the caller runs cleanly on its own coordinator thread without blocking or spawning duplicate pools.
class SharedUtilityWorkQueueLease final {
  public:
    SharedUtilityWorkQueueLease() = default;

    SharedUtilityWorkQueueLease(std::unique_lock<std::mutex> lock, core::WorkQueue* workQueue,
                                std::uint32_t trackedThreadCount = 0U) noexcept
        : lock_(std::move(lock)), workQueue_(workQueue)
#if DERIVEAN_ENABLE_FRAME_PROFILER
          ,
          trackedThreadCount_(lock_.owns_lock() && workQueue_ != nullptr ? trackedThreadCount : 0U),
          leaseStartNanoseconds_(trackedThreadCount_ > 0U ? frameProfiler::readProfilerClockNanoseconds() : 0U)
#endif
    {
#if DERIVEAN_ENABLE_FRAME_PROFILER
        if (trackedThreadCount_ > 0U) {
            frameProfiler::beginGlobalWorkQueueActivity(trackedThreadCount_);
        }
#else
        static_cast<void>(trackedThreadCount);
#endif
    }

    SharedUtilityWorkQueueLease(const SharedUtilityWorkQueueLease&) = delete;
    SharedUtilityWorkQueueLease& operator=(const SharedUtilityWorkQueueLease&) = delete;

#if DERIVEAN_ENABLE_FRAME_PROFILER
    SharedUtilityWorkQueueLease(SharedUtilityWorkQueueLease&& other) noexcept
        : lock_(std::move(other.lock_)), workQueue_(std::exchange(other.workQueue_, nullptr)),
          trackedThreadCount_(std::exchange(other.trackedThreadCount_, 0U)),
          leaseStartNanoseconds_(std::exchange(other.leaseStartNanoseconds_, 0U)) {
    }

    SharedUtilityWorkQueueLease& operator=(SharedUtilityWorkQueueLease&& other) noexcept {
        if (this != &other) {
            finishLeaseTelemetry();
            lock_ = std::move(other.lock_);
            workQueue_ = std::exchange(other.workQueue_, nullptr);
            trackedThreadCount_ = std::exchange(other.trackedThreadCount_, 0U);
            leaseStartNanoseconds_ = std::exchange(other.leaseStartNanoseconds_, 0U);
        }
        return *this;
    }

    ~SharedUtilityWorkQueueLease() {
        finishLeaseTelemetry();
    }
#else
    SharedUtilityWorkQueueLease(SharedUtilityWorkQueueLease&&) noexcept = default;
    SharedUtilityWorkQueueLease& operator=(SharedUtilityWorkQueueLease&&) noexcept = default;
    ~SharedUtilityWorkQueueLease() = default;
#endif

    [[nodiscard]] core::WorkQueue* workQueue() const noexcept {
        return lock_.owns_lock() ? workQueue_ : nullptr;
    }

    [[nodiscard]] explicit operator bool() const noexcept {
        return workQueue() != nullptr;
    }

  private:
#if DERIVEAN_ENABLE_FRAME_PROFILER
    void finishLeaseTelemetry() noexcept {
        if (trackedThreadCount_ > 0U) {
            const std::uint64_t endNanoseconds = frameProfiler::readProfilerClockNanoseconds();
            const std::uint64_t elapsedNanoseconds =
                endNanoseconds >= leaseStartNanoseconds_ ? (endNanoseconds - leaseStartNanoseconds_) : 0U;
            frameProfiler::endGlobalWorkQueueActivity(trackedThreadCount_, elapsedNanoseconds);
            trackedThreadCount_ = 0U;
            leaseStartNanoseconds_ = 0U;
        }
    }
#endif

    std::unique_lock<std::mutex> lock_{};
    core::WorkQueue* workQueue_ = nullptr;
#if DERIVEAN_ENABLE_FRAME_PROFILER
    std::uint32_t trackedThreadCount_ = 0U;
    std::uint64_t leaseStartNanoseconds_ = 0U;
#endif
};

using SharedWorkQueueLease = SharedUtilityWorkQueueLease;

// Attempts to acquire exclusive access to the process-wide shared Performance-core WorkQueue without blocking.
[[nodiscard]] SharedWorkQueueLease tryAcquireSharedPerformanceWorkQueueLease();

// Attempts to acquire exclusive access to the process-wide shared Utility WorkQueue without blocking.
[[nodiscard]] SharedUtilityWorkQueueLease tryAcquireSharedUtilityWorkQueueLease();

// Attempts to acquire exclusive access to the process-wide shared Efficiency-core WorkQueue without blocking.
[[nodiscard]] SharedWorkQueueLease tryAcquireSharedEfficiencyWorkQueueLease();

} // namespace derivean::engine::workerPool
