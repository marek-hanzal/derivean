// Cohesive exact O(N) 3-way area-weighted quickselect quantile reduction and 16-bin hypsometric elevation histogram computation (#97) (282 lines).
#include "planet/fn/ComputeElevationHistogram.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {

namespace {

struct WeightedScalarSample {
    double value = 0.0;
    double areaSquareMeters = 0.0;
};

struct WeightedQuantilePartitionResult {
    double quantileValue = 0.0;
    std::size_t lessEndIndex = 0U;
    std::size_t equalEndIndex = 0U;
    double accumulatedAreaBeforeEqual = 0.0;
    double equalBandArea = 0.0;
};

// Exact O(N) 3-way Dutch National Flag area-weighted quickselect matching full sorted cumulative area scan.
WeightedQuantilePartitionResult selectAreaWeightedQuantileInPlace(
    std::vector<WeightedScalarSample>& samples,
    std::size_t rangeBeginIndex,
    std::size_t rangeEndIndex,
    double initialAccumulatedArea,
    double targetAreaSquareMeters
) noexcept {
    WeightedQuantilePartitionResult result{};
    if (rangeBeginIndex >= rangeEndIndex || samples.empty()) {
        return result;
    }

    std::size_t currentBegin = rangeBeginIndex;
    std::size_t currentEnd = rangeEndIndex;
    double accumulatedBeforeBegin = initialAccumulatedArea;

    while (currentBegin < currentEnd) {
        const std::size_t span = currentEnd - currentBegin;
        const std::size_t middleIndex = currentBegin + (span / 2U);
        const std::size_t lastIndex = currentEnd - 1U;

        // Median-of-three pivot selection prevents worst-case partitioning on sorted or nearly-sorted fields.
        const double firstValue = samples[currentBegin].value;
        const double middleValue = samples[middleIndex].value;
        const double lastValue = samples[lastIndex].value;
        double pivotValue = middleValue;
        if ((firstValue <= middleValue && middleValue <= lastValue) ||
            (lastValue <= middleValue && middleValue <= firstValue)) {
            pivotValue = middleValue;
        } else if ((middleValue <= firstValue && firstValue <= lastValue) ||
                   (lastValue <= firstValue && firstValue <= middleValue)) {
            pivotValue = firstValue;
        } else {
            pivotValue = lastValue;
        }

        std::size_t lessCursor = currentBegin;
        std::size_t scanCursor = currentBegin;
        std::size_t greaterCursor = currentEnd;
        double lessArea = 0.0;
        double equalArea = 0.0;

        while (scanCursor < greaterCursor) {
            const double sampleValue = samples[scanCursor].value;
            if (sampleValue < pivotValue) {
                lessArea += samples[scanCursor].areaSquareMeters;
                std::swap(samples[lessCursor], samples[scanCursor]);
                ++lessCursor;
                ++scanCursor;
            } else if (sampleValue > pivotValue) {
                --greaterCursor;
                std::swap(samples[scanCursor], samples[greaterCursor]);
            } else {
                equalArea += samples[scanCursor].areaSquareMeters;
                ++scanCursor;
            }
        }

        if (accumulatedBeforeBegin + lessArea >= targetAreaSquareMeters && lessCursor > currentBegin) {
            currentEnd = lessCursor;
        } else if (accumulatedBeforeBegin + lessArea + equalArea >= targetAreaSquareMeters ||
                   greaterCursor >= currentEnd) {
            result.quantileValue = pivotValue;
            result.lessEndIndex = lessCursor;
            result.equalEndIndex = greaterCursor;
            result.accumulatedAreaBeforeEqual = accumulatedBeforeBegin + lessArea;
            result.equalBandArea = equalArea;
            return result;
        } else {
            accumulatedBeforeBegin += lessArea + equalArea;
            currentBegin = greaterCursor;
        }
    }

    result.quantileValue = samples[std::min(currentBegin, samples.size() - 1U)].value;
    result.lessEndIndex = currentBegin;
    result.equalEndIndex = currentEnd;
    result.accumulatedAreaBeforeEqual = accumulatedBeforeBegin;
    result.equalBandArea = 0.0;
    return result;
}

FieldDistributionSummary computeFieldSummaryAndCollectSamples(
    std::span<const double> cellValues,
    std::span<const double> cellAreasSquareMeters,
    std::vector<WeightedScalarSample>& samplesBuffer,
    double& totalAreaSquareMetersOutput
) noexcept {
    FieldDistributionSummary summary{};
    totalAreaSquareMetersOutput = 0.0;
    const std::size_t cellCount = std::min(cellValues.size(), cellAreasSquareMeters.size());
    if (cellCount == 0U) {
        return summary;
    }

    samplesBuffer.clear();
    samplesBuffer.reserve(cellCount);
    double minimumValue = std::numeric_limits<double>::max();
    double maximumValue = std::numeric_limits<double>::lowest();
    double weightedSum = 0.0;
    double totalAreaSquareMeters = 0.0;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double value = cellValues[cellIndex];
        const double area = cellAreasSquareMeters[cellIndex];
        if (!std::isfinite(value) || area <= 0.0) {
            continue;
        }
        minimumValue = std::min(minimumValue, value);
        maximumValue = std::max(maximumValue, value);
        weightedSum += value * area;
        totalAreaSquareMeters += area;
        samplesBuffer.push_back(WeightedScalarSample{value, area});
    }

    if (samplesBuffer.empty() || totalAreaSquareMeters <= 0.0) {
        return summary;
    }

    totalAreaSquareMetersOutput = totalAreaSquareMeters;
    summary.minimumValue = minimumValue;
    summary.maximumValue = maximumValue;
    summary.meanValue = weightedSum / totalAreaSquareMeters;

    const double targetArea10 = 0.10 * totalAreaSquareMeters;
    const double targetArea50 = 0.50 * totalAreaSquareMeters;
    const double targetArea90 = 0.90 * totalAreaSquareMeters;

    // Select p50 first, then narrow p10 strictly to the lower partition and p90 strictly to the upper partition.
    const WeightedQuantilePartitionResult medianPartition = selectAreaWeightedQuantileInPlace(
        samplesBuffer, 0U, samplesBuffer.size(), 0.0, targetArea50
    );
    summary.percentile50Value = medianPartition.quantileValue;

    if (medianPartition.accumulatedAreaBeforeEqual >= targetArea10 && medianPartition.lessEndIndex > 0U) {
        const WeightedQuantilePartitionResult lowerPartition = selectAreaWeightedQuantileInPlace(
            samplesBuffer, 0U, medianPartition.lessEndIndex, 0.0, targetArea10
        );
        summary.percentile10Value = lowerPartition.quantileValue;
    } else {
        summary.percentile10Value = medianPartition.quantileValue;
    }

    const double areaThroughMedianBand = medianPartition.accumulatedAreaBeforeEqual + medianPartition.equalBandArea;
    if (areaThroughMedianBand >= targetArea90 || medianPartition.equalEndIndex >= samplesBuffer.size()) {
        summary.percentile90Value = medianPartition.quantileValue;
    } else {
        const WeightedQuantilePartitionResult upperPartition = selectAreaWeightedQuantileInPlace(
            samplesBuffer, medianPartition.equalEndIndex, samplesBuffer.size(), areaThroughMedianBand, targetArea90
        );
        summary.percentile90Value = upperPartition.quantileValue;
    }
    return summary;
}

} // namespace

FieldDistributionSummary computeAreaWeightedFieldSummary(
    std::span<const double> cellValues,
    std::span<const double> cellAreasSquareMeters
) noexcept {
    std::vector<WeightedScalarSample> samplesBuffer;
    double totalAreaSquareMeters = 0.0;
    return computeFieldSummaryAndCollectSamples(
        cellValues, cellAreasSquareMeters, samplesBuffer, totalAreaSquareMeters
    );
}

ElevationHistogram computeAreaWeightedElevationHistogram(
    std::span<const double> cellElevationsMeters,
    std::span<const double> cellAreasSquareMeters
) noexcept {
    ElevationHistogram histogram{};
    std::vector<WeightedScalarSample> samplesBuffer;
    double totalAreaSquareMeters = 0.0;
    const FieldDistributionSummary summary = computeFieldSummaryAndCollectSamples(
        cellElevationsMeters, cellAreasSquareMeters, samplesBuffer, totalAreaSquareMeters
    );
    if (samplesBuffer.empty() || totalAreaSquareMeters <= 0.0) {
        return histogram;
    }

    histogram.minimumElevationMeters = summary.minimumValue;
    histogram.maximumElevationMeters = summary.maximumValue;
    histogram.meanElevationMeters = summary.meanValue;
    histogram.percentile10ElevationMeters = summary.percentile10Value;
    histogram.percentile50ElevationMeters = summary.percentile50Value;
    histogram.percentile90ElevationMeters = summary.percentile90Value;

    const double elevationSpanMeters = histogram.maximumElevationMeters - histogram.minimumElevationMeters;
    const double inverseTotalArea = 1.0 / totalAreaSquareMeters;
    std::array<double, kElevationHistogramBinCount> binAreas{};

    if (elevationSpanMeters <= 1.0e-6) {
        const std::uint32_t centerBinIndex = kElevationHistogramBinCount / 2U;
        binAreas[centerBinIndex] = totalAreaSquareMeters;
        for (std::uint32_t binIndex = 0U; binIndex < kElevationHistogramBinCount; ++binIndex) {
            histogram.binCenterElevationsMeters[binIndex] = histogram.minimumElevationMeters;
        }
    } else {
        const double binWidthMeters = elevationSpanMeters / static_cast<double>(kElevationHistogramBinCount);
        const double inverseBinWidth = static_cast<double>(kElevationHistogramBinCount) / elevationSpanMeters;
        for (std::uint32_t binIndex = 0U; binIndex < kElevationHistogramBinCount; ++binIndex) {
            histogram.binCenterElevationsMeters[binIndex] =
                histogram.minimumElevationMeters + (static_cast<double>(binIndex) + 0.5) * binWidthMeters;
        }
        // Bin directly from the already-filtered contiguous samples buffer without rescanning inputs.
        for (const WeightedScalarSample& sample : samplesBuffer) {
            const double normalizedBin = (sample.value - histogram.minimumElevationMeters) * inverseBinWidth;
            const std::uint32_t binIndex = static_cast<std::uint32_t>(
                std::clamp(
                    static_cast<int>(std::floor(normalizedBin)),
                    0,
                    static_cast<int>(kElevationHistogramBinCount - 1U)
                )
            );
            binAreas[binIndex] += sample.areaSquareMeters;
        }
    }

    double areaFractionSum = 0.0;
    for (std::uint32_t binIndex = 0U; binIndex < kElevationHistogramBinCount; ++binIndex) {
        const double fraction = binAreas[binIndex] * inverseTotalArea;
        histogram.binAreaFractions[binIndex] = fraction;
        areaFractionSum += fraction;
    }
    histogram.totalSurfaceAreaFraction = areaFractionSum;
    return histogram;
}

ElevationHistogram computePlanetElevationHistogram(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state
) noexcept {
    const std::size_t cellCount = std::min<std::size_t>(
        grid.totalCellCount,
        std::min(state.bedrockElevationMeters.size(), state.fluidDepthMeters.size())
    );
    if (cellCount == 0U) {
        return ElevationHistogram{};
    }
    std::vector<double> surfaceElevationsMeters(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        surfaceElevationsMeters[cellIndex] =
            (state.bedrockElevationMeters[cellIndex] + state.fluidDepthMeters[cellIndex]) -
            configuration.referenceFluidDepthMeters;
    }
    return computeAreaWeightedElevationHistogram(
        surfaceElevationsMeters,
        std::span<const double>(grid.cellAreasSquareMeters.data(), cellCount)
    );
}

} // namespace derivean::simulation::planet
