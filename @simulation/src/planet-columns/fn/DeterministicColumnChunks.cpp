#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>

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
    const double* solidAngleData = cellSolidAnglesSteradians.data();
    const double* valueData = values.data();

    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    namespace highway = hwy::HWY_NAMESPACE;
                                    const highway::ScalableTag<double> doubleTag;
                                    const std::size_t laneCount = highway::Lanes(doubleTag);
                                    world::CompensatedSum localWeighted{};
                                    world::CompensatedSum localSolidAngle{};
                                    std::size_t cellIndex = beginIndex;
                                    if (laneCount <= 16U) {
                                        HighwayCompensatedAccumulator weightedAccumulator(doubleTag);
                                        HighwayCompensatedAccumulator solidAngleAccumulator(doubleTag);
                                        for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                                            const auto solidAngleVector =
                                                highway::LoadU(doubleTag, solidAngleData + cellIndex);
                                            const auto valueVector = highway::LoadU(doubleTag, valueData + cellIndex);
                                            weightedAccumulator.accumulate(highway::Mul(solidAngleVector, valueVector));
                                            solidAngleAccumulator.accumulate(solidAngleVector);
                                        }
                                        weightedAccumulator.flushInto(localWeighted);
                                        solidAngleAccumulator.flushInto(localSolidAngle);
                                    }
                                    for (; cellIndex < endIndex; ++cellIndex) {
                                        const double solidAngle = solidAngleData[cellIndex];
                                        world::accumulate(localWeighted, solidAngle * valueData[cellIndex]);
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
