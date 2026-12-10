#pragma once

#include "threading/type/ThreadQualityOfService.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

namespace derivean::engine::threading {

// Native workers with an OS performance or efficiency scheduling preference.
class NativeThreadPool {
  public:
    NativeThreadPool(ThreadQualityOfService qualityOfService, std::uint32_t workerCount = 0U);
    ~NativeThreadPool();

    NativeThreadPool(const NativeThreadPool&) = delete;
    NativeThreadPool& operator=(const NativeThreadPool&) = delete;

    // The calling thread owns slot zero. Each participating worker owns a distinct slot.
    using ParallelTask = std::function<void(std::uint32_t itemIndex, std::uint32_t workerSlot)>;
    void executeParallelFor(std::uint32_t itemCount, const ParallelTask& taskFunction);

    void executeParallelFor(std::uint32_t itemCount, const std::function<void(std::uint32_t)>& taskFunction);

    // Enqueues an asynchronous fire-and-forget background task (ideal for E-core telemetry / disk work).
    void enqueueBackgroundTask(std::function<void()> backgroundTask);

    void waitForBackgroundTasks();

    std::uint32_t workerCount() const noexcept {
        return static_cast<std::uint32_t>(workerThreads_.size());
    }

    ThreadQualityOfService qualityOfService() const noexcept {
        return qualityOfService_;
    }

  private:
    void stopWorkers() noexcept;
    void workerLoop(std::uint32_t workerSlot);
    void runParallelItems(const ParallelTask& task, std::uint32_t itemCount, std::uint32_t workerSlot);

    ThreadQualityOfService qualityOfService_;
    std::vector<std::thread> workerThreads_;
    std::mutex batchMutex_;
    std::mutex queueMutex_;
    std::condition_variable wakeWorkersCondition_;
    std::condition_variable batchFinishedCondition_;

    const ParallelTask* activeParallelTask_ = nullptr;
    std::uint32_t totalParallelItems_ = 0U;
    std::uint32_t parallelWorkerTickets_ = 0U;
    std::uint32_t activeParallelWorkers_ = 0U;
    std::uint64_t parallelBatchGeneration_ = 0ULL;
    std::exception_ptr parallelFailure_;

    std::queue<std::function<void()>> backgroundQueue_;
    std::uint32_t runningBackgroundTasks_ = 0U;
    bool shutdownRequested_ = false;
    // Keep contention on this counter off the state lines on Apple silicon and x64.
    alignas(128) std::atomic<std::uint64_t> nextParallelItem_{0U};
};

} // namespace derivean::engine::threading
