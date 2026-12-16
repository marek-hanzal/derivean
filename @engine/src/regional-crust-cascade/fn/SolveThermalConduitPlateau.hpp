#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

struct ThermalConduitGridSample {
    std::int64_t localColumn = -1;
    std::int64_t localRow = -1;
    double cellAreaSquareMeters = 0.0;
    double elevationMeters = 0.0;
    double fractureAffinity = 0.0;
    double radialFraction = 0.0;
    double affinityScore = 0.0;
};

struct ThermalPlateauSolution {
    double threshold = 0.0;
    double discreteWeightedAreaSquareMeters = 0.0;
    bool valid = false;
};

struct ConduitBasinStatistics {
    double meanElevationMeters = 0.0;
    double elevationStandardDeviationMeters = 0.0;
    double topographicReliefWeight = 0.0;
    double featureContrastWeight = 0.0;
};

[[nodiscard]] inline std::int64_t alignCoordinateDownToStride(std::int64_t value, std::int64_t stride) noexcept {
    const std::int64_t remainder = value % stride;
    return remainder >= 0 ? (value - remainder) : (value - (remainder + stride));
}

[[nodiscard]] inline double evaluateConduitSmoothstep(double value, double edgeStart, double edgeEnd) noexcept {
    if (!(edgeEnd > edgeStart)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double fraction = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0, 1.0);
    return fraction * fraction * (3.0 - 2.0 * fraction);
}

// Smooth C^1 chilled-margin molten channel profile: zero outside the chilled bank, crisp ramp across the thermal
// margin, and uniform 1.0 incandescent liquid core (zero blurry Gaussian skirt).
[[nodiscard]] inline double evaluateChilledMarginPlateauWeight(double score, double threshold,
                                                               double maximumScore) noexcept {
    if (!(score > threshold)) {
        return 0.0;
    }
    const double marginWidth = std::max(0.24 * (maximumScore - threshold), 1.0e-6 * maximumScore);
    const double ramp = std::clamp((score - threshold) / marginWidth, 0.0, 1.0);
    return ramp * ramp * (3.0 - 2.0 * ramp);
}

// Smooth hydrostatic leveling weight inside an active molten basin: zero outside the chilled shore bank, smooth bank
// ramp across [0.08, 0.55], and exact 1.0 horizontal surface leveling across the entire molten lake interior.
[[nodiscard]] inline double evaluateHydrostaticLevelingWeight(double plateauWeight) noexcept {
    return evaluateConduitSmoothstep(plateauWeight, 0.08, 0.55);
}

// Computes area-weighted local elevation & fracture contrast statistics across one world-fixed conduit window so basin
// selection follows real crater bowls, valleys, and fracture troughs while degrading smoothly on flat synthetic
// spheres.
[[nodiscard]] inline ConduitBasinStatistics computeConduitBasinStatistics(
    std::span<const ThermalConduitGridSample> windowSamples) noexcept {
    ConduitBasinStatistics statistics{};
    double totalArea = 0.0;
    double elevationSum = 0.0;
    double fractureSum = 0.0;
    for (const auto& sample : windowSamples) {
        totalArea += sample.cellAreaSquareMeters;
        elevationSum += sample.cellAreaSquareMeters * sample.elevationMeters;
        fractureSum += sample.cellAreaSquareMeters * sample.fractureAffinity;
    }
    if (!(totalArea > 0.0)) {
        return statistics;
    }
    const double meanElevation = elevationSum / totalArea;
    const double meanFracture = fractureSum / totalArea;
    double elevationVarianceSum = 0.0;
    double fractureVarianceSum = 0.0;
    for (const auto& sample : windowSamples) {
        const double elevationOffset = sample.elevationMeters - meanElevation;
        const double fractureOffset = sample.fractureAffinity - meanFracture;
        elevationVarianceSum += sample.cellAreaSquareMeters * elevationOffset * elevationOffset;
        fractureVarianceSum += sample.cellAreaSquareMeters * fractureOffset * fractureOffset;
    }
    const double elevationStandardDeviation = std::sqrt(std::max(0.0, elevationVarianceSum / totalArea));
    const double fractureStandardDeviation = std::sqrt(std::max(0.0, fractureVarianceSum / totalArea));
    statistics.meanElevationMeters = meanElevation;
    statistics.elevationStandardDeviationMeters = elevationStandardDeviation;
    statistics.topographicReliefWeight = evaluateConduitSmoothstep(elevationStandardDeviation, 0.05, 0.60);
    statistics.featureContrastWeight =
        std::max(statistics.topographicReliefWeight, evaluateConduitSmoothstep(fractureStandardDeviation, 0.005, 0.08));
    return statistics;
}

// Evaluates organic topographic-depression & brittle-fracture basin affinity inside a conduit window.
// Flat-top outer Voronoi containment taper (1.0 across r <= 0.65 R_window) eliminates circular radial pancakes on
// cratered plains while smoothly falling back to an isotropic profile on completely uniform flat synthetic spheres.
[[nodiscard]] inline double evaluateConduitBasinAffinityScore(const ConduitBasinStatistics& statistics,
                                                              double elevationMeters, double fractureAffinity,
                                                              double radialFraction) noexcept {
    const double clampedRadial = std::clamp(radialFraction, 0.0, 1.0);
    const double outerContainmentTaper = 1.0 - evaluateConduitSmoothstep(clampedRadial, 0.65, 1.0);
    if (!(outerContainmentTaper > 0.0)) {
        return 0.0;
    }
    const double radialFallbackEnvelope = 1.0 - clampedRadial * clampedRadial;
    const double flatFallbackScore = radialFallbackEnvelope * radialFallbackEnvelope;
    if (!(statistics.featureContrastWeight > 0.0)) {
        return flatFallbackScore;
    }

    const double reliefScaleMeters = std::max(statistics.elevationStandardDeviationMeters, 1.5);
    const double depressionScore =
        0.5 * (1.0 + std::tanh((statistics.meanElevationMeters - elevationMeters) / (0.85 * reliefScaleMeters)));
    const double clampedFracture = std::clamp(fractureAffinity, 0.0, 1.0);
    const double topographicBasinScore = 0.72 * depressionScore + 0.28 * clampedFracture;
    const double combinedBasinScore = statistics.topographicReliefWeight * topographicBasinScore +
                                      (1.0 - statistics.topographicReliefWeight) * clampedFracture;
    const double structuredScore = outerContainmentTaper * (0.03 * radialFallbackEnvelope + 0.97 * combinedBasinScore);
    return statistics.featureContrastWeight * structuredScore +
           (1.0 - statistics.featureContrastWeight) * flatFallbackScore;
}

// Solves the exact 1D monotonic bisection for the chilled-margin threshold matching target incandescent area.
[[nodiscard]] inline ThermalPlateauSolution solveChilledMarginPlateauThreshold(
    std::span<const ThermalConduitGridSample> windowSamples, double maximumAffinityScore,
    double effectiveTargetAreaSquareMeters) noexcept {
    ThermalPlateauSolution solution{};
    if (windowSamples.empty() || !(maximumAffinityScore > 0.0)) {
        return solution;
    }

    const auto evaluateWeightedArea = [&](double threshold) noexcept -> double {
        double areaSum = 0.0;
        for (const auto& sample : windowSamples) {
            areaSum += evaluateChilledMarginPlateauWeight(sample.affinityScore, threshold, maximumAffinityScore) *
                       sample.cellAreaSquareMeters;
        }
        return areaSum;
    };

    double selectedThreshold = 0.0;
    double discreteWeightedAreaSquareMeters = evaluateWeightedArea(0.0);
    if (discreteWeightedAreaSquareMeters > effectiveTargetAreaSquareMeters) {
        double lowerThreshold = 0.0;
        double upperThreshold = maximumAffinityScore * (1.0 - 1.0e-6);
        for (int iteration = 0; iteration < 26; ++iteration) {
            const double midpointThreshold = 0.5 * (lowerThreshold + upperThreshold);
            if (evaluateWeightedArea(midpointThreshold) > effectiveTargetAreaSquareMeters) {
                lowerThreshold = midpointThreshold;
            } else {
                upperThreshold = midpointThreshold;
            }
        }
        selectedThreshold = 0.5 * (lowerThreshold + upperThreshold);
        discreteWeightedAreaSquareMeters = evaluateWeightedArea(selectedThreshold);
    }

    if (discreteWeightedAreaSquareMeters > 1.0e-6) {
        solution.threshold = selectedThreshold;
        solution.discreteWeightedAreaSquareMeters = discreteWeightedAreaSquareMeters;
        solution.valid = true;
    }
    return solution;
}

} // namespace derivean::engine::regionalCrustCascade
