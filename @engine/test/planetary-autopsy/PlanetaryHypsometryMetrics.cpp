#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <utility>
#include <vector>

// Area-weighted two-component Gaussian EM hypsometric bimodality audit and Ashman, Bird & Zepf (1994) Eq. A1
// separation index D = sqrt(2) * |mu_1 - mu_2| / sqrt(sigma_1^2 + sigma_2^2) (docs/credits.md).
namespace derivean::engine::test::planetaryAutopsy {
namespace {

struct AreaElevationSample {
    double elevationMeters = 0.0;
    double areaSquareMeters = 0.0;
};

[[nodiscard]] double computeAreaWeightedQuantile(const std::vector<AreaElevationSample>& ascendingSamples,
                                                 double totalArea, double fraction) noexcept {
    if (ascendingSamples.empty() || !(totalArea > 0.0)) {
        return 0.0;
    }
    const double targetArea = std::clamp(fraction, 0.0, 1.0) * totalArea;
    double accumulatedArea = 0.0;
    for (const auto& sample : ascendingSamples) {
        accumulatedArea += sample.areaSquareMeters;
        if (accumulatedArea >= targetArea) {
            return sample.elevationMeters;
        }
    }
    return ascendingSamples.back().elevationMeters;
}

} // namespace

double resolveAutopsyReferenceSeaLevelMeters(const surfaceExplorer::PlanetarySurfaceRelief& relief) noexcept {
    if (std::isfinite(relief.processFields.referenceBaseElevationMeters)) {
        return relief.processFields.referenceBaseElevationMeters;
    }
    if (!relief.hasAuthoritativeSurfaceWater || relief.hydrosphere.cellWaterSurfaceElevationMeters.empty()) {
        return 0.0;
    }
    double weightedSum = 0.0;
    double weightCount = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < relief.hydrosphere.cellWaterDepthMeters.size(); ++cellIndex) {
        if (relief.hydrosphere.cellWaterDepthMeters[cellIndex] > 200.0F) {
            weightedSum += relief.hydrosphere.cellWaterSurfaceElevationMeters[cellIndex];
            weightCount += 1.0;
        }
    }
    return weightCount > 0.0 ? (weightedSum / weightCount) : 0.0;
}

HypsometricBimodalityMetrics computeHypsometricBimodalityMetrics(
    const simulation::planetColumns::PlanetColumns& columns, const surfaceExplorer::PlanetarySurfaceRelief& relief) {
    HypsometricBimodalityMetrics metrics{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return metrics;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double seaLevelMeters = resolveAutopsyReferenceSeaLevelMeters(relief);
    metrics.referenceSeaLevelMeters = seaLevelMeters;

    std::vector<AreaElevationSample> samples;
    samples.reserve(cellCount);
    double totalArea = 0.0;
    double dryLandArea = 0.0;
    double oceanArea = 0.0;
    double shelfArea = 0.0;
    double weightedMean = 0.0;
    metrics.minimumElevationMeters = std::numeric_limits<double>::infinity();
    metrics.maximumElevationMeters = -std::numeric_limits<double>::infinity();

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double relativeElevation = columns.elevationMeters[cellIndex] - seaLevelMeters;
        const double waterDepth = relief.hasAuthoritativeSurfaceWater
                                      ? static_cast<double>(relief.hydrosphere.cellWaterDepthMeters[cellIndex])
                                      : 0.0;
        const bool isDry = waterDepth <= 0.05 && (!relief.hasAuthoritativeSurfaceWater || relativeElevation >= -0.5);
        totalArea += area;
        weightedMean += area * relativeElevation;
        metrics.minimumElevationMeters = std::min(metrics.minimumElevationMeters, relativeElevation);
        metrics.maximumElevationMeters = std::max(metrics.maximumElevationMeters, relativeElevation);
        if (isDry) {
            dryLandArea += area;
        } else if (relativeElevation >= -250.0) {
            shelfArea += area;
        } else {
            oceanArea += area;
        }
        samples.push_back({relativeElevation, area});
    }
    if (!(totalArea > 0.0)) {
        return metrics;
    }
    weightedMean /= totalArea;
    double weightedVariance = 0.0;
    for (const auto& sample : samples) {
        const double delta = sample.elevationMeters - weightedMean;
        weightedVariance += sample.areaSquareMeters * delta * delta;
    }
    const double globalStandardDeviation = std::sqrt(std::max(weightedVariance / totalArea, 1.0));
    metrics.dryLandAreaFraction = dryLandArea / totalArea;
    metrics.oceanicAreaFraction = oceanArea / totalArea;
    metrics.continentalShelfAreaFraction = shelfArea / totalArea;

    std::ranges::sort(samples, [](const AreaElevationSample& first, const AreaElevationSample& second) noexcept {
        return first.elevationMeters < second.elevationMeters;
    });

    // Area-weighted 2-component Gaussian mixture EM (Ashman, Bird & Zepf 1994) for objective hypsometric bimodality.
    double lowerMean = computeAreaWeightedQuantile(samples, totalArea, 0.25);
    double upperMean = computeAreaWeightedQuantile(samples, totalArea, 0.80);
    double lowerVariance = std::max(0.25 * globalStandardDeviation * globalStandardDeviation, 250'000.0);
    double upperVariance = std::max(0.25 * globalStandardDeviation * globalStandardDeviation, 250'000.0);
    double lowerWeight = 0.65;
    double upperWeight = 0.35;
    constexpr double minimumVarianceSquareMeters = 2'500.0;
    for (int iteration = 0; iteration < 48; ++iteration) {
        const double inverseLowerStandardDeviation = 1.0 / std::sqrt(lowerVariance);
        const double inverseUpperStandardDeviation = 1.0 / std::sqrt(upperVariance);
        double lowerResponsibilityArea = 0.0;
        double upperResponsibilityArea = 0.0;
        double lowerWeightedElevation = 0.0;
        double upperWeightedElevation = 0.0;
        double lowerWeightedSquare = 0.0;
        double upperWeightedSquare = 0.0;
        for (const auto& sample : samples) {
            const double lowerStandardScore = (sample.elevationMeters - lowerMean) * inverseLowerStandardDeviation;
            const double upperStandardScore = (sample.elevationMeters - upperMean) * inverseUpperStandardDeviation;
            const double lowerDensity =
                lowerWeight * inverseLowerStandardDeviation * std::exp(-0.5 * lowerStandardScore * lowerStandardScore);
            const double upperDensity =
                upperWeight * inverseUpperStandardDeviation * std::exp(-0.5 * upperStandardScore * upperStandardScore);
            const double denominator = lowerDensity + upperDensity;
            const double lowerPosterior = denominator > 1.0e-300 ? (lowerDensity / denominator) : 0.5;
            const double lowerAreaContribution = sample.areaSquareMeters * lowerPosterior;
            const double upperAreaContribution = sample.areaSquareMeters * (1.0 - lowerPosterior);
            lowerResponsibilityArea += lowerAreaContribution;
            upperResponsibilityArea += upperAreaContribution;
            lowerWeightedElevation += lowerAreaContribution * sample.elevationMeters;
            upperWeightedElevation += upperAreaContribution * sample.elevationMeters;
            lowerWeightedSquare += lowerAreaContribution * sample.elevationMeters * sample.elevationMeters;
            upperWeightedSquare += upperAreaContribution * sample.elevationMeters * sample.elevationMeters;
        }
        if (lowerResponsibilityArea > 1.0e-6 * totalArea && upperResponsibilityArea > 1.0e-6 * totalArea) {
            lowerWeight = std::clamp(lowerResponsibilityArea / totalArea, 0.02, 0.98);
            upperWeight = 1.0 - lowerWeight;
            lowerMean = lowerWeightedElevation / lowerResponsibilityArea;
            upperMean = upperWeightedElevation / upperResponsibilityArea;
            lowerVariance = std::max((lowerWeightedSquare / lowerResponsibilityArea) - lowerMean * lowerMean,
                                     minimumVarianceSquareMeters);
            upperVariance = std::max((upperWeightedSquare / upperResponsibilityArea) - upperMean * upperMean,
                                     minimumVarianceSquareMeters);
        }
    }
    if (lowerMean > upperMean) {
        std::swap(lowerMean, upperMean);
        std::swap(lowerVariance, upperVariance);
        std::swap(lowerWeight, upperWeight);
    }
    metrics.oceanModeMeanMeters = lowerMean;
    metrics.oceanModeStandardDeviationMeters = std::sqrt(lowerVariance);
    metrics.continentalModeMeanMeters = upperMean;
    metrics.continentalModeStandardDeviationMeters = std::sqrt(upperVariance);
    metrics.modalSeparationMeters = std::abs(upperMean - lowerMean);
    metrics.ashmanBimodalityIndex =
        std::numbers::sqrt2 * metrics.modalSeparationMeters / std::sqrt(lowerVariance + upperVariance);

    const double splitQuantile = std::clamp(lowerWeight, 0.15, 0.85);
    constexpr double quantileWindowHalfWidth = 0.04;
    const double upperElevation =
        computeAreaWeightedQuantile(samples, totalArea, std::min(0.98, splitQuantile + quantileWindowHalfWidth));
    const double lowerElevation =
        computeAreaWeightedQuantile(samples, totalArea, std::max(0.02, splitQuantile - quantileWindowHalfWidth));
    metrics.continentalSlopeGradientMetersPerAreaUnit =
        (upperElevation - lowerElevation) / (2.0 * quantileWindowHalfWidth);
    metrics.unimodalGaussianSlopeMetersPerAreaUnit = globalStandardDeviation * std::sqrt(2.0 * std::numbers::pi);
    metrics.slopeRatioOverGaussian = metrics.continentalSlopeGradientMetersPerAreaUnit /
                                     std::max(metrics.unimodalGaussianSlopeMetersPerAreaUnit, 1.0);

    constexpr std::size_t binCount = 64U;
    std::array<double, binCount> histogramAreas{};
    const double rangeSpan = std::max(metrics.maximumElevationMeters - metrics.minimumElevationMeters, 1.0);
    const auto mapToBin = [&](double elevationMeters) noexcept {
        const double normalized = (elevationMeters - metrics.minimumElevationMeters) / rangeSpan;
        return static_cast<std::size_t>(std::clamp(std::floor(normalized * static_cast<double>(binCount)), 0.0,
                                                   static_cast<double>(binCount - 1U)));
    };
    for (const auto& sample : samples) {
        histogramAreas[mapToBin(sample.elevationMeters)] += sample.areaSquareMeters / totalArea;
    }
    const std::size_t lowerPeakBin = mapToBin(lowerMean);
    const std::size_t upperPeakBin = mapToBin(upperMean);
    const double smallerPeak = std::max(std::min(histogramAreas[lowerPeakBin], histogramAreas[upperPeakBin]), 1.0e-9);
    double minimumValleyHeight = smallerPeak;
    for (std::size_t binIndex = std::min(lowerPeakBin, upperPeakBin); binIndex <= std::max(lowerPeakBin, upperPeakBin);
         ++binIndex) {
        minimumValleyHeight = std::min(minimumValleyHeight, histogramAreas[binIndex]);
    }
    metrics.histogramValleyToPeakRatio = std::clamp(minimumValleyHeight / smallerPeak, 0.0, 1.0);
    return metrics;
}

} // namespace derivean::engine::test::planetaryAutopsy
