#include "threading/service/NativeThreadPool.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <algorithm>

namespace derivean::engine::threading {

NativeThreadPool::NativeThreadPool(ThreadQualityOfService qualityOfService, std::uint32_t workerCount)
    : qualityOfService_(qualityOfService) {
    const std::uint32_t hardwareThreads = std::thread::hardware_concurrency();
    std::uint32_t resolvedCount = workerCount;
    if (resolvedCount == 0U) {
        if (qualityOfService == ThreadQualityOfService::PerformanceCore) {
            resolvedCount = std::clamp(hardwareThreads > 2U ? hardwareThreads / 2U : 2U, 1U, 6U);
        } else {
            resolvedCount = std::clamp(hardwareThreads > 4U ? 2U : 1U, 1U, 4U);
        }
    }

    workerThreads_.reserve(resolvedCount);
    for (std::uint32_t workerIndex = 0; workerIndex < resolvedCount; ++workerIndex) {
        workerThreads_.emplace_back(&NativeThreadPool::workerLoop, this);
    }
}

NativeThreadPool::~NativeThreadPool() {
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

void NativeThreadPool::executeParallelFor(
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
        activeParallelTask_ = &taskFunction;
        totalParallelItems_ = itemCount;
        nextParallelItem_.store(0U, std::memory_order_relaxed);
        activeParallelWorkers_ = static_cast<std::uint32_t>(workerThreads_.size());
        parallelBatchGeneration_ += 1ULL;
    }
    wakeWorkersCondition_.notify_all();

    for (;;) {
        const std::uint32_t claimedIndex = nextParallelItem_.fetch_add(1U, std::memory_order_relaxed);
        if (claimedIndex >= itemCount) {
            break;
        }
        taskFunction(claimedIndex);
    }

    std::unique_lock<std::mutex> lock(queueMutex_);
    batchFinishedCondition_.wait(lock, [this]() { return activeParallelWorkers_ == 0U; });
    activeParallelTask_ = nullptr;
}

void NativeThreadPool::enqueueBackgroundTask(std::function<void()> backgroundTask) {
    if (!backgroundTask) {
        return;
    }
    {
        std::lock_guard<std::mutex> lock(queueMutex_);
        backgroundQueue_.push(std::move(backgroundTask));
    }
    wakeWorkersCondition_.notify_one();
}

void NativeThreadPool::waitForBackgroundTasks() {
    std::unique_lock<std::mutex> lock(queueMutex_);
    batchFinishedCondition_.wait(lock, [this]() {
        return backgroundQueue_.empty() && runningBackgroundTasks_ == 0U;
    });
}

void NativeThreadPool::workerLoop() {
    applyCurrentThreadQualityOfService(qualityOfService_);
    std::uint64_t observedGeneration = 0ULL;

    for (;;) {
        const std::function<void(std::uint32_t)>* localParallelTask = nullptr;
        std::uint32_t localParallelCount = 0U;
        std::function<void()> localBackgroundTask;

        {
            std::unique_lock<std::mutex> lock(queueMutex_);
            wakeWorkersCondition_.wait(lock, [this, observedGeneration]() {
                return shutdownRequested_ ||
                       parallelBatchGeneration_ != observedGeneration ||
                       !backgroundQueue_.empty();
            });
            if (shutdownRequested_) {
                return;
            }
            if (parallelBatchGeneration_ != observedGeneration) {
                observedGeneration = parallelBatchGeneration_;
                localParallelTask = activeParallelTask_;
                localParallelCount = totalParallelItems_;
            } else if (!backgroundQueue_.empty()) {
                localBackgroundTask = std::move(backgroundQueue_.front());
                backgroundQueue_.pop();
                runningBackgroundTasks_ += 1U;
            }
        }

        if (localParallelTask != nullptr) {
            for (;;) {
                const std::uint32_t claimedIndex = nextParallelItem_.fetch_add(1U, std::memory_order_relaxed);
                if (claimedIndex >= localParallelCount) {
                    break;
                }
                (*localParallelTask)(claimedIndex);
            }
            std::lock_guard<std::mutex> lock(queueMutex_);
            activeParallelWorkers_ -= 1U;
            if (activeParallelWorkers_ == 0U) {
                batchFinishedCondition_.notify_all();
            }
        } else if (localBackgroundTask) {
            localBackgroundTask();
            std::lock_guard<std::mutex> lock(queueMutex_);
            runningBackgroundTasks_ -= 1U;
            if (backgroundQueue_.empty() && runningBackgroundTasks_ == 0U) {
                batchFinishedCondition_.notify_all();
            }
        }
    }
}

} // namespace derivean::engine::threading
