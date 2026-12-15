#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::radialMechanics {

// Dispatches independent per-column work across WorkQueue in deterministic contiguous chunks.
// Callers must write only to column-disjoint slots and perform any global reduction sequentially.
template <typename EvaluateColumn>
void dispatchColumnWork(std::uint32_t columnCount, core::WorkQueue* workQueue, EvaluateColumn&& evaluateColumn) {
    constexpr std::uint32_t parallelColumnThreshold = 64U;
    if (workQueue == nullptr || columnCount < parallelColumnThreshold) {
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            evaluateColumn(columnIndex);
        }
        return;
    }
    constexpr std::size_t chunkSize = 32U;
    const std::size_t chunkCount = (static_cast<std::size_t>(columnCount) + chunkSize - 1U) / chunkSize;
    workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * chunkSize;
        const std::size_t endColumn = std::min(beginColumn + chunkSize, static_cast<std::size_t>(columnCount));
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            evaluateColumn(static_cast<std::uint32_t>(columnIndex));
        }
    });
}

} // namespace derivean::simulation::radialMechanics
