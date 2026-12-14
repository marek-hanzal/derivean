#pragma once

#include <cmath>
#include <numeric>

namespace derivean::simulation::thermodynamics::mixture {
// Linear interpolation inside a sign bracket (Brent 1971, section 2, docs/credits.md).
// Force a bisection every fourth trial so an endpoint cannot stall the search indefinitely.
[[nodiscard]] inline double bracketTrial(double lower, double upper, double lowerResidual, double upperResidual,
                                         unsigned iteration) {
    if (iteration % 4 != 3) {
        const double share = lowerResidual / (lowerResidual - upperResidual);
        const double trial = std::lerp(lower, upper, share);
        if (trial > lower && trial < upper) {
            return trial;
        }
    }
    return std::midpoint(lower, upper);
}
} // namespace derivean::simulation::thermodynamics::mixture
