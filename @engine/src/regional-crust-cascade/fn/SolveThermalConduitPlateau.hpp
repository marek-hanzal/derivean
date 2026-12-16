#pragma once

#include <algorithm>
#include <cstdint>
#include <span>

namespace derivean::engine::regionalCrustCascade {

struct ThermalConduitGridSample {
    std::int64_t localColumn = -1;
    std::int64_t localRow = -1;
    double cellAreaSquareMeters = 0.0;
    double affinityScore = 0.0;
};

struct ThermalPlateauSolution {
    double threshold = 0.0;
    double discreteWeightedAreaSquareMeters = 0.0;
    bool valid = false;
};

[[nodiscard]] inline std::int64_t alignCoordinateDownToStride(std::int64_t value, std::int64_t stride) noexcept {
    const std::int64_t remainder = value % stride;
    return remainder >= 0 ? (value - remainder) : (value - (remainder + stride));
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
