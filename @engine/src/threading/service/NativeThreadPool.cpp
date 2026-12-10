#include "threading/service/NativeThreadPool.hpp"

#include "threading/fn/ApplyThreadQualityOfService.hpp"
#include "threading/fn/PreferredNativeWorkerCount.hpp"

#include <algorithm>

namespace derivean::engine::threading {

NativeThreadPool::NativeThreadPool(ThreadQualityOfService qualityOfService, std::uint32_t workerCount)
    : qualityOfService_(qualityOfService) {
    const std::uint32_t resolvedCount = workerCount == 0U ? preferredNativeWorkerCount(qualityOfService) : workerCount;
    workerThreads_.reserve(resolvedCount);
    try {
        for (std::uint32_t workerIndex = 0; workerIndex < resolvedCount; ++workerIndex) {
            workerThreads_.emplace_back(&NativeThreadPool::workerLoop, this, workerIndex + 1U);
        }
    } catch (...) {
        stopWorkers();
        throw;
    }
}

NativeThreadPool::~NativeThreadPool() {
    stopWorkers();
}

void NativeThreadPool::stopWorkers() noexcept {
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

void NativeThreadPool::executeParallelFor(std::uint32_t itemCount,
                                          const std::function<void(std::uint32_t)>& taskFunction) {
    executeParallelFor(itemCount, [&](std::uint32_t itemIndex, std::uint32_t) {
        taskFunction(itemIndex);
    });
}

void NativeThreadPool::runParallelItems(const ParallelTask& task, std::uint32_t itemCount, std::uint32_t workerSlot) {
    const std::uint32_t batchSize = std::max(1U, itemCount / (4U * (workerCount() + 1U)));
    while (true) {
        const auto first = nextParallelItem_.fetch_add(batchSize, std::memory_order_relaxed);
        if (first >= itemCount) {
            return;
        }
        const auto end = std::min<std::uint64_t>(itemCount, first + batchSize);
        for (auto itemIndex = first; itemIndex < end; ++itemIndex) {
            task(static_cast<std::uint32_t>(itemIndex), workerSlot);
        }
    }
}

void NativeThreadPool::executeParallelFor(std::uint32_t itemCount, const ParallelTask& taskFunction) {
    const std::lock_guard serialBatches(batchMutex_);
    if (itemCount <= 1U || workerThreads_.empty()) {
        for (std::uint32_t itemIndex = 0; itemIndex < itemCount; ++itemIndex) {
            taskFunction(itemIndex, 0U);
        }
        return;
    }
    const auto requestedWorkers = std::min(itemCount - 1U, workerCount());
    {
        const std::lock_guard lock(queueMutex_);
        activeParallelTask_ = &taskFunction;
        parallelFailure_ = nullptr;
        totalParallelItems_ = itemCount;
        nextParallelItem_.store(0U, std::memory_order_relaxed);
        parallelWorkerTickets_ = requestedWorkers;
        ++parallelBatchGeneration_;
    }
    for (std::uint32_t worker = 0; worker < requestedWorkers; ++worker) {
        wakeWorkersCondition_.notify_one();
    }
    // Only workers that actually claimed a ticket need to complete the batch.
    // Close admission after the calling thread has claimed all outstanding items.
    try {
        runParallelItems(taskFunction, itemCount, 0U);
    } catch (...) {
        const std::lock_guard lock(queueMutex_);
        if (!parallelFailure_) {
            parallelFailure_ = std::current_exception();
        }
    }
    std::unique_lock lock(queueMutex_);
    parallelWorkerTickets_ = 0U;
    batchFinishedCondition_.wait(lock, [this] {
        return activeParallelWorkers_ == 0U;
    });
    activeParallelTask_ = nullptr;
    if (parallelFailure_) {
        std::rethrow_exception(parallelFailure_);
    }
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

void NativeThreadPool::workerLoop(std::uint32_t workerSlot) {
    applyCurrentThreadQualityOfService(qualityOfService_);
    std::uint64_t observedGeneration = 0ULL;

    for (;;) {
        const ParallelTask* localParallelTask = nullptr;
        std::uint32_t localParallelCount = 0U;
        std::function<void()> localBackgroundTask;

        {
            std::unique_lock<std::mutex> lock(queueMutex_);
            wakeWorkersCondition_.wait(lock, [this, observedGeneration]() {
                return shutdownRequested_ ||
                       (parallelWorkerTickets_ != 0U && parallelBatchGeneration_ != observedGeneration) ||
                       !backgroundQueue_.empty();
            });
            if (shutdownRequested_) {
                return;
            }
            if (parallelWorkerTickets_ != 0U && parallelBatchGeneration_ != observedGeneration) {
                --parallelWorkerTickets_;
                ++activeParallelWorkers_;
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
            std::exception_ptr failure;
            try {
                runParallelItems(*localParallelTask, localParallelCount, workerSlot);
            } catch (...) {
                failure = std::current_exception();
            }
            const std::lock_guard lock(queueMutex_);
            if (failure && !parallelFailure_) {
                parallelFailure_ = failure;
            }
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
