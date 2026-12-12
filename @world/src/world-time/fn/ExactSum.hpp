#pragma once
#include <utility>

namespace derivean::world {
// Knuth TwoSum (credits.md). Compare high words, then the rounding residual.
// A subsecond interval must be distinguishable even at a geological epoch.
[[nodiscard]] inline std::pair<double, double> exactSum(double firstValue, double secondValue) noexcept {
    const double roundedSum = firstValue + secondValue;
    const double virtualSecondValue = roundedSum - firstValue;
    const double roundingResidual =
        (firstValue - (roundedSum - virtualSecondValue)) + (secondValue - virtualSecondValue);
    return {roundedSum, roundingResidual};
}
} // namespace derivean::world
