#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <vector>

namespace derivean::simulation::sphericalMultigrid::detail {

inline constexpr std::size_t parallelConjugateGradientCellThreshold = 4096U;

[[nodiscard]] constexpr std::size_t chooseConjugateGradientChunkSize(std::size_t count) noexcept {
    return count >= 16384U ? 1281U : 2048U;
}

template <typename Callback>
inline void dispatchConjugateGradientChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkSize = chooseConjugateGradientChunkSize(count);
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + chunkSize - 1U) / chunkSize);
    if (workQueue != nullptr && count >= parallelConjugateGradientCellThreshold && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * chunkSize;
            const std::size_t end = std::min(begin + chunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * chunkSize;
            const std::size_t end = std::min(begin + chunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

[[nodiscard]] double computeDeterministicSimdDotProduct(std::span<const double> left, std::span<const double> right,
                                                        std::vector<double>& chunkSums, core::WorkQueue* workQueue);

} // namespace derivean::simulation::sphericalMultigrid::detail
