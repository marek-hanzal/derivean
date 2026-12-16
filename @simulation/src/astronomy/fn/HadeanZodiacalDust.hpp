#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

struct HadeanZodiacalDustProfile {
    double densityBoostMultiplier = 1.0;
    double warmthFraction = 0.0;
};

// Evaluates exponential decay of early Hadean protoplanetary zodiacal debris over 0..100 Myr
// down to the modern cool Zodiacal Light reference (Leinert et al. 1998).
[[nodiscard]] inline HadeanZodiacalDustProfile evaluateHadeanZodiacalDust(double geologicalAgeYears) noexcept {
    constexpr double protoplanetaryDecayTimescaleYears = 25'000'000.0;
    constexpr double primordialPeakExcessMultiplier = 2.8;
    const double clampedAgeYears = std::max(0.0, geologicalAgeYears);
    const double decayFactor = std::exp(-clampedAgeYears / protoplanetaryDecayTimescaleYears);
    return {
        .densityBoostMultiplier = 1.0 + primordialPeakExcessMultiplier * decayFactor,
        .warmthFraction = std::clamp(decayFactor, 0.0, 1.0),
    };
}

} // namespace derivean::simulation::astronomy
