#pragma once

#include "parallel-execution/schema/ParallelExecutor.hpp"

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <mutex>
#include <thread>
#include <vector>

namespace derivean::simulation::test {

class PersistentTestThreadPool final {
  public:
    PersistentTestThreadPool() : slotCount_(std::clamp<std::size_t>(std::thread::hardware_concurrency(), 1U, 16U)) {
        workers_.reserve(slotCount_ > 1U ? slotCount_ - 1U : 0U);
        for (std::size_t slotIndex = 1U; slotIndex < slotCount_; ++slotIndex) {
            workers_.emplace_back([this, slotIndex] {
                workerLoop(slotIndex);
            });
        }
    }

    ~PersistentTestThreadPool() {
        {
            std::scoped_lock lock(mutex_);
            stopping_ = true;
        }
        workAvailable_.notify_all();
        workers_.clear();
    }

    PersistentTestThreadPool(const PersistentTestThreadPool&) = delete;
    PersistentTestThreadPool& operator=(const PersistentTestThreadPool&) = delete;

    [[nodiscard]] ParallelExecutor executor() noexcept {
        return ParallelExecutor{
            this,
            slotCount_,
            [](void* context, std::size_t itemCount, ParallelExecutor::Task task, void* taskContext) noexcept {
                static_cast<PersistentTestThreadPool*>(context)->dispatch(itemCount, task, taskContext);
            },
        };
    }

  private:
    void dispatch(std::size_t itemCount, ParallelExecutor::Task task, void* taskContext) noexcept {
        if (itemCount == 0U) {
            return;
        }
        if (slotCount_ <= 1U || itemCount == 1U) {
            for (std::size_t item = 0U; item < itemCount; ++item) {
                task(taskContext, item, 0U);
            }
            return;
        }
        const std::size_t activeWorkers = std::min(workers_.size(), itemCount - 1U);
        {
            std::scoped_lock lock(mutex_);
            task_ = task;
            taskContext_ = taskContext;
            itemCount_ = itemCount;
            nextItem_.store(0U, std::memory_order_relaxed);
            remainingWorkers_ = activeWorkers;
            activeWorkerLimit_ = activeWorkers;
            ++generation_;
        }
        workAvailable_.notify_all();
        runItems(0U);
        std::unique_lock lock(mutex_);
        batchCompleted_.wait(lock, [&] {
            return remainingWorkers_ == 0U;
        });
    }

    void runItems(std::size_t slotIndex) noexcept {
        for (;;) {
            const std::size_t item = nextItem_.fetch_add(1U, std::memory_order_relaxed);
            if (item >= itemCount_) {
                return;
            }
            task_(taskContext_, item, slotIndex);
        }
    }

    void workerLoop(std::size_t slotIndex) noexcept {
        std::size_t seenGeneration = 0U;
        for (;;) {
            std::unique_lock lock(mutex_);
            workAvailable_.wait(lock, [&] {
                return stopping_ || generation_ != seenGeneration;
            });
            if (stopping_) {
                return;
            }
            seenGeneration = generation_;
            const bool participate = slotIndex <= activeWorkerLimit_;
            lock.unlock();
            if (participate) {
                runItems(slotIndex);
                lock.lock();
                if (--remainingWorkers_ == 0U) {
                    batchCompleted_.notify_one();
                }
            }
        }
    }

    std::size_t slotCount_ = 1U;
    std::mutex mutex_;
    std::condition_variable workAvailable_;
    std::condition_variable batchCompleted_;
    ParallelExecutor::Task task_ = nullptr;
    void* taskContext_ = nullptr;
    std::size_t itemCount_ = 0U;
    std::atomic<std::size_t> nextItem_{0U};
    std::size_t generation_ = 0U;
    std::size_t activeWorkerLimit_ = 0U;
    std::size_t remainingWorkers_ = 0U;
    bool stopping_ = false;
    // Destroy worker threads before synchronization primitives and shared state.
    std::vector<std::jthread> workers_;
};

[[nodiscard]] inline ParallelExecutor makeTestParallelExecutor() {
    static PersistentTestThreadPool pool;
    return pool.executor();
}

} // namespace derivean::simulation::test
