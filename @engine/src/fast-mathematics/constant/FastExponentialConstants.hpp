// Remez minimax polynomial coefficients and Cody-Waite range-reduction constants for bit-exact
// fast exponential (base e and base 2) over float and double (Cody & Waite 1980; Muller et al. 2018;
// Google Highway; docs/credits.md).
#pragma once

#include <cstdint>

namespace derivean::engine::fastMathematics::constants {

// Rounding-to-nearest-even IEEE-754 shifter constants (1.5 * 2^23 for float, 1.5 * 2^52 for double;
// Muller et al. 2018, Handbook of Floating-Point Arithmetic). Exact for |value| <= 2^21 (float) / 2^50 (double).
inline constexpr float roundingShifterFloat = 12'582'912.0f;
inline constexpr double roundingShifterDouble = 6'755'399'441'055'744.0;

// Reciprocal of ln(2) for base-e to base-2 exponent reduction.
inline constexpr float inverseNaturalLogarithmOfTwoFloat = 1.4426950408889634f;
inline constexpr double inverseNaturalLogarithmOfTwoDouble = 1.44269504088896340736;

// Cody-Waite split ln(2) = high + low where trailing mantissa bits of high are zero so k * high is exact
// without fused multiply-add for all normal and subnormal exponents (|k| <= 150 float, |k| <= 1080 double).
inline constexpr float naturalLogarithmOfTwoHighFloat = 6.93115234375e-01f;            // 0x3F317000 (14 exact bits)
inline constexpr float naturalLogarithmOfTwoLowFloat = 3.19461832987e-05f;             // 0x3805FDF4
inline constexpr double naturalLogarithmOfTwoHighDouble = 6.931471805596629565116e-01; // 0x3FE62E42FEFA3000 (41 bits)
inline constexpr double naturalLogarithmOfTwoLowDouble = 2.823529056303157712259e-13;  // 0x3D53DE6AF278ECE6

// Normal-range fast-path bounds (|x| < bound guarantees normal output with |k| <= 125 float / 1021 double,
// so single-shift 2^k scaling is bit-for-bit identical to split 2^k1 * 2^k2 scaling).
inline constexpr float exponentialFastPathBoundFloat = 86.5f;
inline constexpr double exponentialFastPathBoundDouble = 707.5;

// Exponential overflow and subnormal-underflow domain bounds (unitless exponent arguments).
inline constexpr float exponentialUnderflowBoundFloat = -104.0f;
inline constexpr float exponentialOverflowBoundFloat = 88.72283935546875f;
inline constexpr double exponentialUnderflowBoundDouble = -745.1332191019412;
inline constexpr double exponentialOverflowBoundDouble = 709.7827128933840;

// Base-2 exponential overflow and subnormal-underflow domain bounds.
inline constexpr float baseTwoExponentialUnderflowBoundFloat = -150.0f;
inline constexpr float baseTwoExponentialOverflowBoundFloat = 128.0f;
inline constexpr double baseTwoExponentialUnderflowBoundDouble = -1075.0;
inline constexpr double baseTwoExponentialOverflowBoundDouble = 1024.0;

// IEEE-754 exponent field biases and mantissa bit widths.
inline constexpr std::int32_t ieeeExponentBiasFloat = 127;
inline constexpr std::int64_t ieeeExponentBiasDouble = 1023;
inline constexpr int ieeeMantissaBitsFloat = 23;
inline constexpr int ieeeMantissaBitsDouble = 52;

// Degree-6 Remez minimax coefficients for exp(r) = 1 + r + r^2 * (c2 + c3*r + c4*r^2 + c5*r^3 + c6*r^4)
// on [-ln(2)/2, ln(2)/2] (maximum approximation error 3.13e-9 in both float and double, exact exp(0) = 1).
inline constexpr double exponentialCoefficientTwo = 5.00000009512830967e-01;
inline constexpr double exponentialCoefficientThree = 1.66665188988536467e-01;
inline constexpr double exponentialCoefficientFour = 4.16662059856752615e-02;
inline constexpr double exponentialCoefficientFive = 8.36888223028075563e-03;
inline constexpr double exponentialCoefficientSix = 1.39504788802055266e-03;

// Degree-6 Remez minimax coefficients for 2^f = 1 + f * (c1 + c2*f + ... + c6*f^5) on [-0.5, 0.5]
// (maximum approximation error 1.95e-9 in both float and double, exact 2^0 = 1).
inline constexpr double baseTwoExponentialCoefficientOne = 6.93147207677441202e-01;
inline constexpr double baseTwoExponentialCoefficientTwo = 2.40226507294569569e-01;
inline constexpr double baseTwoExponentialCoefficientThree = 5.55032517689397764e-02;
inline constexpr double baseTwoExponentialCoefficientFour = 9.61809730585417091e-03;
inline constexpr double baseTwoExponentialCoefficientFive = 1.34012370769736613e-03;
inline constexpr double baseTwoExponentialCoefficientSix = 1.54453948438594189e-04;

} // namespace derivean::engine::fastMathematics::constants
