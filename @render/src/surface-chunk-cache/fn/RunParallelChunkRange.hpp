#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>

namespace derivean::render::world {

template <typename ProcessItem>
void runParallelChunkRange(std::size_t itemCount, core::WorkQueue* workQueue, const ProcessItem& processItem) {
    constexpr std::size_t minimumParallelChunkCount = 8U;
    if (itemCount == 0U) {
        return;
    }
    if (workQueue == nullptr || itemCount < minimumParallelChunkCount) {
        for (std::size_t index = 0U; index < itemCount; ++index) {
            processItem(index);
        }
        return;
    }
    workQueue->runBatch(itemCount, [&](std::size_t index) {
        processItem(index);
    });
}

template <typename ProcessWorkerLoop>
void runDynamicWorkStealingWorkers(std::size_t itemCount, core::WorkQueue* workQueue, std::size_t minimumParallelCount,
                                   const ProcessWorkerLoop& runWorkerWithClaim) {
    if (itemCount == 0U) {
        return;
    }
    std::atomic<std::size_t> nextItemIndex{0U};
    const auto claimNextIndex = [&]() noexcept -> std::size_t {
        return nextItemIndex.fetch_add(1U, std::memory_order_relaxed);
    };
    if (workQueue == nullptr || itemCount < minimumParallelCount) {
        runWorkerWithClaim(claimNextIndex);
        return;
    }
    const std::size_t workerCount = std::min(itemCount, workQueue->threadCount());
    workQueue->runBatch(workerCount, [&](std::size_t /*workerIndex*/) {
        runWorkerWithClaim(claimNextIndex);
    });
}

} // namespace derivean::render::world
