#pragma once

#include <cmath>

namespace derivean::sim {

// Quarter powers of x ≥ 0 from square roots, which IEEE 754 rounds correctly on every platform
// (docs/credits/libraries.md#platform-documentation): within two units in the last place of the
// exact power (test/Tables.cpp), and the same bits on macOS and Windows, where std::pow comes from
// each platform's own library. Unlike std::pow, quarterRoot(-0) is -0; a negative x gives NaN.
inline float quarterRoot(float x) { return std::sqrt(std::sqrt(x)); }
inline float threeQuarterPower(float x) {
    const float root = std::sqrt(x);
    return root * std::sqrt(root);
}
inline float fiveQuarterPower(float x) { return x * std::sqrt(std::sqrt(x)); }

} // namespace derivean::sim
