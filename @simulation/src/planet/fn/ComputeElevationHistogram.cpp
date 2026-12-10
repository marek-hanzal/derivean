#include "planet/fn/ComputeElevationHistogram.hpp"
#include "planet/distribution/fn/CollectAreaWeightedFieldSummary.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {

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

} // namespace derivean::simulation::planet
