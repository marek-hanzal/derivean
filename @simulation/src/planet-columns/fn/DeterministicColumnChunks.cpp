#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>

namespace derivean::simulation::planetColumns {

template class DeterministicChunkBuffer<double>;
template class DeterministicChunkBuffer<std::uint8_t>;
template class DeterministicChunkBuffer<std::uint32_t>;
template class DeterministicChunkBuffer<std::size_t>;

double sumDeterministicChunkTotals(std::span<const double> chunkTotals) noexcept {
    world::CompensatedSum total{};
    for (const double value : chunkTotals) {
        world::accumulate(total, value);
    }
    return world::combined(total);
}

double computeSolidAngleWeightedMean(std::span<const double> cellSolidAnglesSteradians, std::span<const double> values,
                                     double fallbackValue, core::WorkQueue* workQueue) {
    const std::size_t cellCount = std::min(cellSolidAnglesSteradians.size(), values.size());
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    if (chunkCount == 0U) {
        return fallbackValue;
    }
    DeterministicChunkBuffer<double> chunkWeightedSum(chunkCount, 0.0);
    DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    double* weightedSumPointer = chunkWeightedSum.data();
    double* solidAnglePointer = chunkSolidAngle.data();
    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    world::CompensatedSum localWeighted{};
                                    world::CompensatedSum localSolidAngle{};
                                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                                        const double solidAngle = cellSolidAnglesSteradians[cellIndex];
                                        world::accumulate(localWeighted, solidAngle * values[cellIndex]);
                                        world::accumulate(localSolidAngle, solidAngle);
                                    }
                                    weightedSumPointer[chunkIndex] = world::combined(localWeighted);
                                    solidAnglePointer[chunkIndex] = world::combined(localSolidAngle);
                                });
    const double totalSolidAngle = sumDeterministicChunkTotals(chunkSolidAngle.span());
    return totalSolidAngle > 0.0 ? (sumDeterministicChunkTotals(chunkWeightedSum.span()) / totalSolidAngle)
                                 : fallbackValue;
}

} // namespace derivean::simulation::planetColumns
