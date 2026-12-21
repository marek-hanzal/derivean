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
    workQueue->runBatch(itemCount, [&](std::size_t index) {
        processItem(index);
    });
}

} // namespace derivean::render::world
