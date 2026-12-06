#pragma once

#include "threading/type/ThreadQualityOfService.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

namespace derivean::engine::threading {

// RAII native thread pool pinned via OS QoS to either Performance cores (P-cores) or Efficiency cores (E-cores).
class NativeThreadPool {
public:
    NativeThreadPool(ThreadQualityOfService qualityOfService, std::uint32_t workerCount = 0U);
    ~NativeThreadPool();

    NativeThreadPool(const NativeThreadPool&) = delete;
    NativeThreadPool& operator=(const NativeThreadPool&) = delete;

    // Parallel work-stealing loop across pool workers + calling thread.
    void executeParallelFor(std::uint32_t itemCount, const std::function<void(std::uint32_t)>& taskFunction);

    // Enqueues an asynchronous fire-and-forget background task (ideal for E-core telemetry / disk work).
    void enqueueBackgroundTask(std::function<void()> backgroundTask);

    void waitForBackgroundTasks();

    std::uint32_t workerCount() const noexcept { return static_cast<std::uint32_t>(workerThreads_.size()); }
    ThreadQualityOfService qualityOfService() const noexcept { return qualityOfService_; }

private:
    void workerLoop();

    ThreadQualityOfService qualityOfService_;
    std::vector<std::thread> workerThreads_;
    std::mutex queueMutex_;
    std::condition_variable wakeWorkersCondition_;
    std::condition_variable batchFinishedCondition_;

    const std::function<void(std::uint32_t)>* activeParallelTask_ = nullptr;
    std::uint32_t totalParallelItems_ = 0U;
    std::atomic<std::uint32_t> nextParallelItem_{0U};
    std::uint32_t activeParallelWorkers_ = 0U;
    std::uint64_t parallelBatchGeneration_ = 0ULL;

    std::queue<std::function<void()>> backgroundQueue_;
    std::uint32_t runningBackgroundTasks_ = 0U;
    bool shutdownRequested_ = false;
};

} // namespace derivean::engine::threading
