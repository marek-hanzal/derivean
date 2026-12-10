#pragma once

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"

#include <algorithm>

namespace derivean::simulation::astronomy {

// For distance root r = sqrt(a/a_present), r^13 is affine in time. The mean
// of r^power is endRoot^power times this factor. Cancel the root difference
// analytically so arbitrarily small time intervals keep their precision.
inline DoubleDoubleValue computeTidalDistanceRootPowerFactor(const DoubleDoubleValue& startRoot,
                                                             const DoubleDoubleValue& endRoot, int power) noexcept {
    constexpr int tidalPower = 13;
    const int integratedPower = tidalPower + power;
    const auto rootRatio = divideDoubleDouble(startRoot, endRoot);
    const auto one = makeDoubleDouble(1.0);
    auto geometricSum = one;
    auto numerator = one;
    auto denominator = one;
    for (int termCount = 2; termCount <= std::max(tidalPower, integratedPower); ++termCount) {
        geometricSum = addDoubleDouble(one, multiplyDoubleDouble(geometricSum, rootRatio));
        if (termCount == integratedPower) {
            numerator = geometricSum;
        }
        if (termCount == tidalPower) {
            denominator = geometricSum;
        }
    }
    return divideDoubleDouble(multiplyDoubleDouble(makeDoubleDouble(tidalPower), numerator),
                              multiplyDoubleDouble(makeDoubleDouble(integratedPower), denominator));
}

} // namespace derivean::simulation::astronomy
