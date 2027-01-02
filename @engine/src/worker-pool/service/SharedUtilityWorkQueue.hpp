#pragma once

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

    SharedUtilityWorkQueueLease(std::unique_lock<std::mutex> lock, core::WorkQueue* workQueue) noexcept
        : lock_(std::move(lock)), workQueue_(workQueue) {
    }

    SharedUtilityWorkQueueLease(const SharedUtilityWorkQueueLease&) = delete;
    SharedUtilityWorkQueueLease& operator=(const SharedUtilityWorkQueueLease&) = delete;
    SharedUtilityWorkQueueLease(SharedUtilityWorkQueueLease&&) noexcept = default;
    SharedUtilityWorkQueueLease& operator=(SharedUtilityWorkQueueLease&&) noexcept = default;
    ~SharedUtilityWorkQueueLease() = default;

    [[nodiscard]] core::WorkQueue* workQueue() const noexcept {
        return lock_.owns_lock() ? workQueue_ : nullptr;
    }

    [[nodiscard]] explicit operator bool() const noexcept {
        return workQueue() != nullptr;
    }

  private:
    std::unique_lock<std::mutex> lock_{};
    core::WorkQueue* workQueue_ = nullptr;
};

using SharedWorkQueueLease = SharedUtilityWorkQueueLease;

// Attempts to acquire exclusive access to the process-wide shared Performance-core WorkQueue without blocking.
[[nodiscard]] SharedWorkQueueLease tryAcquireSharedPerformanceWorkQueueLease();

// Attempts to acquire exclusive access to the process-wide shared Utility WorkQueue without blocking.
[[nodiscard]] SharedUtilityWorkQueueLease tryAcquireSharedUtilityWorkQueueLease();

// Attempts to acquire exclusive access to the process-wide shared Efficiency-core WorkQueue without blocking.
[[nodiscard]] SharedWorkQueueLease tryAcquireSharedEfficiencyWorkQueueLease();

} // namespace derivean::engine::workerPool
