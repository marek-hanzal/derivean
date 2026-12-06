#include "fluid/service/FluidWorkerPool.hpp"

#include <algorithm>

namespace derivean::engine::fluid {

FluidWorkerPool::FluidWorkerPool(std::uint32_t workerCount) {
    const std::uint32_t hardwareThreads = std::thread::hardware_concurrency();
    const std::uint32_t resolvedWorkerCount = (workerCount > 0U)
        ? workerCount
        : std::clamp(hardwareThreads > 1U ? hardwareThreads - 1U : 1U, 1U, 6U);

    workerThreads_.reserve(resolvedWorkerCount);
    for (std::uint32_t workerIndex = 0; workerIndex < resolvedWorkerCount; ++workerIndex) {
        workerThreads_.emplace_back(&FluidWorkerPool::workerLoop, this);
    }
}

FluidWorkerPool::~FluidWorkerPool() {
    {
        std::lock_guard<std::mutex> lock(queueMutex_);
        shutdownRequested_ = true;
    }
    wakeWorkersCondition_.notify_all();
    for (std::thread& workerThread : workerThreads_) {
        if (workerThread.joinable()) {
            workerThread.join();
        }
    }
}

void FluidWorkerPool::executeParallelFor(
    std::uint32_t itemCount,
    const std::function<void(std::uint32_t)>& taskFunction
) {
    if (itemCount == 0U) {
        return;
    }
    if (itemCount == 1U || workerThreads_.empty()) {
        for (std::uint32_t itemIndex = 0; itemIndex < itemCount; ++itemIndex) {
            taskFunction(itemIndex);
        }
        return;
    }

    {
        std::lock_guard<std::mutex> lock(queueMutex_);
        activeTask_ = &taskFunction;
        totalItemCount_ = itemCount;
        nextItemIndex_.store(0U, std::memory_order_relaxed);
        activeWorkerCount_ = static_cast<std::uint32_t>(workerThreads_.size());
        batchGeneration_ += 1ULL;
    }
    wakeWorkersCondition_.notify_all();

    // Calling thread also participates in work stealing so zero main-thread cycles sit idle.
    for (;;) {
        const std::uint32_t claimedIndex = nextItemIndex_.fetch_add(1U, std::memory_order_relaxed);
        if (claimedIndex >= itemCount) {
            break;
        }
        taskFunction(claimedIndex);
    }

    std::unique_lock<std::mutex> lock(queueMutex_);
    batchFinishedCondition_.wait(lock, [this]() { return activeWorkerCount_ == 0U; });
    activeTask_ = nullptr;
}

void FluidWorkerPool::workerLoop() {
    std::uint64_t observedGeneration = 0ULL;
    for (;;) {
        const std::function<void(std::uint32_t)>* localTask = nullptr;
        std::uint32_t localItemCount = 0U;
        {
            std::unique_lock<std::mutex> lock(queueMutex_);
            wakeWorkersCondition_.wait(lock, [this, observedGeneration]() {
                return shutdownRequested_ || batchGeneration_ != observedGeneration;
            });
            if (shutdownRequested_) {
                return;
            }
            observedGeneration = batchGeneration_;
            localTask = activeTask_;
            localItemCount = totalItemCount_;
        }

        if (localTask != nullptr) {
            for (;;) {
                const std::uint32_t claimedIndex = nextItemIndex_.fetch_add(1U, std::memory_order_relaxed);
                if (claimedIndex >= localItemCount) {
                    break;
                }
                (*localTask)(claimedIndex);
            }
        }

        {
            std::lock_guard<std::mutex> lock(queueMutex_);
            activeWorkerCount_ -= 1U;
            if (activeWorkerCount_ == 0U) {
                batchFinishedCondition_.notify_one();
            }
        }
    }
}

} // namespace derivean::engine::fluid
