#pragma once

#include "astronomy/solar/constant/ReferenceSolarConstant.hpp"

#include <algorithm>

namespace derivean::simulation::astronomy {

// Gough (1981) continuous main-sequence solar luminosity evolution S(t) = S_0 / [1 + 0.4 * (1 - t / t_sun)],
// with normalized solar age clamped to [0.0, 1.5] (0..6.85 Gyr; docs/credits.md).
[[nodiscard]] inline double evaluateGoughSolarConstantWattsPerSquareMeter(
    double presentSolarConstantWattsPerSquareMeter, double geologicalAgeSeconds,
    double solarMainSequenceAgeSeconds) noexcept {
    if (!(presentSolarConstantWattsPerSquareMeter > 0.0)) {
        return 0.0;
    }
    const double clampedMainSequenceAgeSeconds = std::max(solarMainSequenceAgeSeconds, 1.0);
    const double normalizedSolarAge = std::clamp(geologicalAgeSeconds / clampedMainSequenceAgeSeconds,
                                                 minimumGoughNormalizedSolarAge, maximumGoughNormalizedSolarAge);
    return presentSolarConstantWattsPerSquareMeter / (1.0 + 0.4 * (1.0 - normalizedSolarAge));
}

} // namespace derivean::simulation::astronomy
