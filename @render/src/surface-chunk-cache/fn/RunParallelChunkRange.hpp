#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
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
    const std::size_t batchCount = std::clamp<std::size_t>(itemCount / 4U, 2U, 32U);
    workQueue->runBatch(batchCount, [&](std::size_t batchIndex) {
        const std::size_t beginIndex = (batchIndex * itemCount) / batchCount;
        const std::size_t endIndex = ((batchIndex + 1U) * itemCount) / batchCount;
        for (std::size_t index = beginIndex; index < endIndex; ++index) {
            processItem(index);
        }
    });
}

} // namespace derivean::render::world
