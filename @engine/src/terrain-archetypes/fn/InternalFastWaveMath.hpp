#pragma once

#include "fast-mathematics/fn/FastSineCosine.hpp"

#include <algorithm>

namespace derivean::engine::terrainArchetypes::detail {

// Delegates hot procedural wavelet trigonometry to the canonical bit-exact Google Highway fast-mathematics kernel
// (< 2e-9 error across all quadrants, zero libm calls, identical bits across macOS arm64 and Windows x64).
inline void evaluateFastSineCosineRadians(double phaseRadians, double& sineOut, double& cosineOut) noexcept {
    const auto pair = fastMathematics::evaluateFastSineCosine(phaseRadians);
    sineOut = pair.sine;
    cosineOut = pair.cosine;
}

[[nodiscard]] inline double evaluateFastCosineRadians(double phaseRadians) noexcept {
    return fastMathematics::evaluateFastCosine(phaseRadians);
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
