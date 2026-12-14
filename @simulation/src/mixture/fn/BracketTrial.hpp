#pragma once

#include "mixture/schema/Constituent.hpp"
#include <cmath>
#include <numeric>
#include <span>

namespace derivean::simulation::thermodynamics::mixture {
// Linear interpolation inside a sign bracket (Brent 1971, section 2, docs/credits.md).
// Split every fourth trial, first at an enclosed solidus intersection, then by bisection.
[[nodiscard]] inline double bracketTrial(double lower, double upper, double lowerResidual, double upperResidual,
                                         unsigned iteration, std::span<const Constituent> pressureConstituents = {}) {
    if (iteration % 4 != 3) {
        const double share = lowerResidual / (lowerResidual - upperResidual);
        const double trial = std::lerp(lower, upper, share);
        if (trial > lower && trial < upper) {
            return trial;
        }
    }
    for (const auto& constituent : pressureConstituents) {
        const auto pressure = constituent.law->solidusIntersectionPascals;
        if (pressure && lower < *pressure && *pressure < upper) {
            return *pressure;
        }
    }
    return std::midpoint(lower, upper);
}
} // namespace derivean::simulation::thermodynamics::mixture
