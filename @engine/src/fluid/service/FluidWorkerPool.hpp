#pragma once

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace derivean::engine::fluid {

// RAII worker thread pool for parallel execution of independent fluid cascade rings.
class FluidWorkerPool {
public:
    explicit FluidWorkerPool(std::uint32_t workerCount = 0U);
    ~FluidWorkerPool();

    FluidWorkerPool(const FluidWorkerPool&) = delete;
    FluidWorkerPool& operator=(const FluidWorkerPool&) = delete;

    // Executes taskFunction(index) for index in [0, itemCount) across worker threads and waits for completion.
    void executeParallelFor(std::uint32_t itemCount, const std::function<void(std::uint32_t)>& taskFunction);

private:
    void workerLoop();

    std::vector<std::thread> workerThreads_;
    std::mutex queueMutex_;
    std::condition_variable wakeWorkersCondition_;
    std::condition_variable batchFinishedCondition_;

    const std::function<void(std::uint32_t)>* activeTask_ = nullptr;
    std::uint32_t totalItemCount_ = 0U;
    std::atomic<std::uint32_t> nextItemIndex_{0U};
    std::uint32_t activeWorkerCount_ = 0U;
    std::uint64_t batchGeneration_ = 0ULL;
    bool shutdownRequested_ = false;
};

} // namespace derivean::engine::fluid
