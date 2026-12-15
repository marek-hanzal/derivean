#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>

namespace derivean::simulation::surfaceFlow {

// Dispatches contiguous index chunks across WorkQueue without altering chunk boundaries,
// ensuring fixed-order reductions produce bit-identical results across 1 and N threads.
template <typename EvaluateChunk>
void dispatchSurfaceFlowChunks(std::size_t itemCount, std::size_t chunkSize, core::WorkQueue* workQueue,
                               EvaluateChunk&& evaluateChunk) {
    const std::size_t chunkCount = (itemCount + chunkSize - 1U) / chunkSize;
    if (workQueue == nullptr || chunkCount <= 2U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            evaluateChunk(chunkIndex);
        }
        return;
    }
    workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
        evaluateChunk(chunkIndex);
    });
}

} // namespace derivean::simulation::surfaceFlow
