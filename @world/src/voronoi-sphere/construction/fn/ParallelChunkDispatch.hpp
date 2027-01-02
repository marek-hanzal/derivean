#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::world::voronoiSphere {

template <typename RangeEvaluation>
inline void runParallelIndexChunks(core::WorkQueue* workQueue, std::size_t totalCount, std::size_t chunkSize,
                                   RangeEvaluation&& evaluateRange) {
    if (totalCount == 0U) {
        return;
    }
    if (workQueue == nullptr || workQueue->threadCount() <= 1U || totalCount <= chunkSize) {
        evaluateRange(std::size_t{0U}, totalCount);
        return;
    }
    const std::size_t chunkCount = (totalCount + chunkSize - 1U) / chunkSize;
    workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
        const std::size_t beginIndex = chunkIndex * chunkSize;
        const std::size_t endIndex = std::min(beginIndex + chunkSize, totalCount);
        evaluateRange(beginIndex, endIndex);
    });
}

} // namespace derivean::world::voronoiSphere
