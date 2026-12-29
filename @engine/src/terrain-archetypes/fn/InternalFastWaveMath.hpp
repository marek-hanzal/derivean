#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Range-reduced degree-7/8 polynomial approximation of (sin(phase), cos(phase)) with maximum error < 3.1e-7 across
// all quadrants and zero libm calls for hot procedural wavelet inner loops.
inline void evaluateFastSineCosineRadians(double phaseRadians, double& sineOut, double& cosineOut) noexcept {
    constexpr double twoOverPi = 2.0 / std::numbers::pi;
    constexpr double halfPi = 0.5 * std::numbers::pi;
    const double quarterTurns = std::floor(phaseRadians * twoOverPi + 0.5);
    const std::uint64_t quadrantMask = static_cast<std::uint64_t>(static_cast<std::int64_t>(quarterTurns)) & 3ULL;
    const double reduced = phaseRadians - quarterTurns * halfPi;
    const double reducedSquared = reduced * reduced;
    const double sineReduced =
        reduced * (1.0 + reducedSquared * (-1.0 / 6.0 + reducedSquared * (1.0 / 120.0 - reducedSquared / 5040.0)));
    const double cosineReduced =
        1.0 + reducedSquared *
                  (-0.5 + reducedSquared * (1.0 / 24.0 + reducedSquared * (-1.0 / 720.0 + reducedSquared / 40320.0)));
    switch (quadrantMask) {
    case 0ULL:
        sineOut = sineReduced;
        cosineOut = cosineReduced;
        return;
    case 1ULL:
        sineOut = cosineReduced;
        cosineOut = -sineReduced;
        return;
    case 2ULL:
        sineOut = -sineReduced;
        cosineOut = -cosineReduced;
        return;
    default:
        sineOut = -cosineReduced;
        cosineOut = sineReduced;
        return;
    }
}

[[nodiscard]] inline double evaluateFastCosineRadians(double phaseRadians) noexcept {
    constexpr double twoOverPi = 2.0 / std::numbers::pi;
    constexpr double halfPi = 0.5 * std::numbers::pi;
    const double quarterTurns = std::floor(phaseRadians * twoOverPi + 0.5);
    const std::uint64_t quadrantMask = static_cast<std::uint64_t>(static_cast<std::int64_t>(quarterTurns)) & 3ULL;
    const double reduced = phaseRadians - quarterTurns * halfPi;
    const double reducedSquared = reduced * reduced;
    if ((quadrantMask & 1ULL) == 0ULL) {
        const double cosineReduced =
            1.0 +
            reducedSquared *
                (-0.5 + reducedSquared * (1.0 / 24.0 + reducedSquared * (-1.0 / 720.0 + reducedSquared / 40320.0)));
        return (quadrantMask & 2ULL) == 0ULL ? cosineReduced : -cosineReduced;
    }
    const double sineReduced =
        reduced * (1.0 + reducedSquared * (-1.0 / 6.0 + reducedSquared * (1.0 / 120.0 - reducedSquared / 5040.0)));
    return (quadrantMask & 2ULL) == 0ULL ? -sineReduced : sineReduced;
}

// Rational Pade [7/6] approximation of tanh(value) with maximum error < 1e-6 on [-2.5, 2.5] and zero libm calls.
[[nodiscard]] inline double evaluateFastHyperbolicTangent(double value) noexcept {
    if (value >= 4.2) {
        return 1.0;
    }
    if (value <= -4.2) {
        return -1.0;
    }
    const double squared = value * value;
    const double numerator = value * (135135.0 + squared * (17325.0 + squared * (378.0 + squared)));
    const double denominator = 135135.0 + squared * (62370.0 + squared * (3150.0 + squared * 28.0));
    return std::clamp(numerator / denominator, -1.0, 1.0);
}

} // namespace derivean::engine::terrainArchetypes::detail
