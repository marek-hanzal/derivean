// Remez minimax polynomial coefficients and normalization constants for bit-exact zero-division fast
// natural logarithm on [2/3, 4/3) and extended-precision float32 power evaluation (Cody & Waite 1980,
// Ch. 5; Dekker 1971; docs/credits.md).
#pragma once

#include <cstdint>

namespace derivean::engine::fastMathematics::constants {

// Minimum normal positive IEEE-754 thresholds and subnormal scaling multipliers (2^25 float, 2^54 double).
inline constexpr float minimumNormalFloat = 1.1754943508222875e-38f;
inline constexpr float subnormalScaleMultiplierFloat = 33'554'432.0f;
inline constexpr float subnormalExponentCorrectionFloat = -25.0f;

inline constexpr double minimumNormalDouble = 2.2250738585072014e-308;
inline constexpr double subnormalScaleMultiplierDouble = 18'014'398'509'481'984.0;
inline constexpr double subnormalExponentCorrectionDouble = -54.0;

// Bit difference (bit_cast(1.0) - bit_cast(2/3)) normalizing double mantissa into [2/3, 4/3) so |m - 1| <= 1/3
// and zero divisions are required in double natural logarithm and double power evaluation.
inline constexpr std::uint64_t logarithmTwoThirdsOffsetDouble = 0x000AAAAAAAAAAAABULL;

// Bit difference (bit_cast(1.0) - bit_cast(sqrt(0.5))) normalizing float mantissa into [sqrt(0.5), sqrt(2))
// for float32 natural logarithm and extended-precision Dekker-split power evaluation.
inline constexpr std::uint32_t logarithmSquareRootHalfOffsetFloat = 0x004AFB0DU;

// Odd Remez minimax coefficients for float32 ln((1 + s)/(1 - s)) = 2*s + s^3 * (c1 + c2*s^2 + c3*s^4)
// on |s| <= 3 - 2*sqrt(2) ~= 0.17157288 (maximum approximation error 1.77e-10, exact ln(1) = 0).
inline constexpr float logarithmOddCoefficientOneFloat = 6.66668167029580983e-01f;
inline constexpr float logarithmOddCoefficientTwoFloat = 3.99736034826289111e-01f;
inline constexpr float logarithmOddCoefficientThreeFloat = 2.99612650895344335e-01f;

// Degree-11 Remez minimax coefficients for double ln(1 + x) = x + x^2 * (c2 + c3*x + ... + c11*x^9)
// on x in [-1/3, +1/3] (maximum approximation error 1.30e-10, zero division, exact ln(1) = 0).
inline constexpr double logarithmPolynomialCoefficientTwo = -5.00000041172777188e-01;
inline constexpr double logarithmPolynomialCoefficientThree = 3.33333474828940712e-01;
inline constexpr double logarithmPolynomialCoefficientFour = -2.49994462951763891e-01;
inline constexpr double logarithmPolynomialCoefficientFive = 1.99987584819277475e-01;
inline constexpr double logarithmPolynomialCoefficientSix = -1.66899477455580508e-01;
inline constexpr double logarithmPolynomialCoefficientSeven = 1.43245257851183777e-01;
inline constexpr double logarithmPolynomialCoefficientEight = -1.20833312547056898e-01;
inline constexpr double logarithmPolynomialCoefficientNine = 1.05576019267856175e-01;
inline constexpr double logarithmPolynomialCoefficientTen = -1.32637430424906805e-01;
inline constexpr double logarithmPolynomialCoefficientEleven = 1.26869581025969069e-01;

// Dekker 12-bit mantissa truncation mask and split 2 / ln(2) constants for extended-precision float32 fastPow
// (~35-bit intermediate exponent * log2(base) preventing relative error amplification above 3.4e-7).
inline constexpr std::uint32_t dekkerSplitMaskFloat = 0xFFFFF000U;
inline constexpr float twoOverNaturalLogarithmOfTwoHighFloat = 2.8847656250e+00f; // 0x4038A000 (12 exact bits)
inline constexpr float twoOverNaturalLogarithmOfTwoLowFloat = 6.2445679214e-04f;  // 0x3A23B296

// Base-2 logarithm remainder series coefficients (2 / ((2*k + 1) * ln(2))) for float32 fastPow.
inline constexpr float baseTwoLogarithmCoefficientOneFloat = 9.61796693925975554e-01f;
inline constexpr float baseTwoLogarithmCoefficientTwoFloat = 5.77078016355585332e-01f;
inline constexpr float baseTwoLogarithmCoefficientThreeFloat = 4.12198583111132380e-01f;
inline constexpr float baseTwoLogarithmCoefficientFourFloat = 3.20598897975325185e-01f;

// Coarse exponent * log2(base) guard thresholds preventing intermediate overflow/Inf-Inf NaN before range reduction.
inline constexpr float powerCoarseUnderflowBoundFloat = -151.0f;
inline constexpr float powerCoarseOverflowBoundFloat = 129.0f;

} // namespace derivean::engine::fastMathematics::constants
