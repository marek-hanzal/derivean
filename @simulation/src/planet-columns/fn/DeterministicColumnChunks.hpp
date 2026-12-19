#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace derivean::simulation::planetColumns {

inline constexpr std::size_t deterministicColumnChunkSize = 512U;
inline constexpr std::size_t deterministicEdgeChunkSize = 1024U;

[[nodiscard]] inline std::size_t computeDeterministicChunkCount(std::size_t itemCount, std::size_t chunkSize) noexcept {
    if (itemCount == 0U || chunkSize == 0U) {
        return 0U;
    }
    return (itemCount + chunkSize - 1U) / chunkSize;
}

// Dispatches contiguous index chunks across WorkQueue while preserving identical chunk boundaries on 1T and NT so
// chunked CompensatedSum reductions and floating-point accumulation trees stay bitwise identical across thread counts.
template <typename Callback>
inline void dispatchDeterministicChunks(std::size_t itemCount, std::size_t chunkSize, core::WorkQueue* workQueue,
                                        Callback&& callback) {
    const std::size_t chunkCount = computeDeterministicChunkCount(itemCount, chunkSize);
    if (chunkCount == 0U) {
        return;
    }
    const auto executeChunk = [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginIndex = chunkIndex * chunkSize;
        const std::size_t endIndex = std::min(itemCount, beginIndex + chunkSize);
        callback(chunkIndex, beginIndex, endIndex);
    };
    if (workQueue != nullptr && chunkCount > 1U) {
        workQueue->runBatch(chunkCount, executeChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            executeChunk(chunkIndex);
        }
    }
}

[[nodiscard]] inline double sumDeterministicChunkTotals(std::span<const double> chunkTotals) noexcept {
    world::CompensatedSum total{};
    for (const double value : chunkTotals) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

} // namespace derivean::simulation::planetColumns
