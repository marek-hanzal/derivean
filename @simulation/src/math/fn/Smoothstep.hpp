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

} // namespace derivean::simulation::math
