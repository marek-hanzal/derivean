#pragma once

#include <algorithm>

namespace derivean::simulation::math {

// C^1 cubic Hermite smoothstep on [0, 1] with zero first derivatives at both endpoints.
[[nodiscard]] inline double evaluateSmoothStep01(double value) noexcept {
    const double clampedFraction = std::clamp(value, 0.0, 1.0);
    return clampedFraction * clampedFraction * (3.0 - 2.0 * clampedFraction);
}

// C^1 cubic Hermite smoothstep mapped from [lowerEdge, upperEdge] onto [0, 1].
[[nodiscard]] inline double evaluateSmoothStep(double lowerEdge, double upperEdge, double value) noexcept {
    if (upperEdge <= lowerEdge) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    return evaluateSmoothStep01((value - lowerEdge) / (upperEdge - lowerEdge));
}

// C^2 quintic smoothstep on [0, 1] with zero first and second derivatives at both endpoints (Perlin 2002).
[[nodiscard]] inline double evaluateSmootherStep01(double value) noexcept {
    const double clampedFraction = std::clamp(value, 0.0, 1.0);
    return clampedFraction * clampedFraction * clampedFraction *
           (clampedFraction * (clampedFraction * 6.0 - 15.0) + 10.0);
}

// C^2 quintic smoothstep mapped from [lowerEdge, upperEdge] onto [0, 1].
[[nodiscard]] inline double evaluateSmootherStep(double lowerEdge, double upperEdge, double value) noexcept {
    if (upperEdge <= lowerEdge) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    return evaluateSmootherStep01((value - lowerEdge) / (upperEdge - lowerEdge));
}

// Symmetric compact-support C^2 polynomial smooth maximum with half-width smoothingHalfWidth >= 0.
// Equals std::max(firstValue, secondValue) identically whenever |firstValue - secondValue| >= smoothingHalfWidth.
[[nodiscard]] inline double evaluateSmoothMaximum(double firstValue, double secondValue,
                                                  double smoothingHalfWidth) noexcept {
    const double difference = firstValue - secondValue;
    if (!(smoothingHalfWidth > 0.0) || difference >= smoothingHalfWidth) {
        return std::max(firstValue, secondValue);
    }
    if (difference <= -smoothingHalfWidth) {
        return secondValue;
    }
    const double normalizedFraction = (difference + smoothingHalfWidth) / (2.0 * smoothingHalfWidth);
    const double cubedFraction = normalizedFraction * normalizedFraction * normalizedFraction;
    return secondValue + (2.0 * smoothingHalfWidth) * cubedFraction * (1.0 - 0.5 * normalizedFraction);
}

// Symmetric compact-support C^2 polynomial smooth minimum with half-width smoothingHalfWidth >= 0.
// Equals std::min(firstValue, secondValue) identically whenever |firstValue - secondValue| >= smoothingHalfWidth.
[[nodiscard]] inline double evaluateSmoothMinimum(double firstValue, double secondValue,
                                                  double smoothingHalfWidth) noexcept {
    return -evaluateSmoothMaximum(-firstValue, -secondValue, smoothingHalfWidth);
}

} // namespace derivean::simulation::math
