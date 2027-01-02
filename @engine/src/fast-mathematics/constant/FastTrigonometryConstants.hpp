// Remez minimax polynomial coefficients and Cody-Waite range-reduction constants for bit-exact fast
// sine/cosine and two-argument arc tangent over float and double (Cody & Waite 1980, Ch. 8 & 11; docs/credits.md).
#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::fastMathematics::constants {

// Reciprocal of pi/2 = 2/pi for quadrant range reduction.
inline constexpr float twoOverPiFloat = 6.36619772367581343e-01f;
inline constexpr double twoOverPiDouble = 6.36619772367581343076e-01;

// Exact Cody-Waite quadrant reduction bounds (radians):
// float 4-part (8+8+8+24 bits) exact for |k| < 2^16 (|angle| < 102,943 rad);
// double 3-part (26+26+53 bits) exact for |k| < 2^27 (|angle| < 2.1e8 rad).
inline constexpr float codyWaiteMaximumAngleFloat = 100'000.0f;
inline constexpr double codyWaiteMaximumAngleDouble = 200'000'000.0;

// 4-part Cody-Waite split of pi/2 for float (parts 1..3 have 8 exact mantissa bits each so k * part is exact).
inline constexpr float piHalfPartOneFloat = 1.5703125000e+00f;
inline constexpr float piHalfPartTwoFloat = 4.8255920410e-04f;
inline constexpr float piHalfPartThreeFloat = 1.2665987015e-06f;
inline constexpr float piHalfPartFourFloat = 9.9209362947e-10f;

// 3-part Cody-Waite split of pi/2 for double (parts 1..2 have 26 exact mantissa bits each so k * part is exact).
inline constexpr double piHalfPartOneDouble = 1.57079631090164185e+00;
inline constexpr double piHalfPartTwoDouble = 1.58932547122958567e-08;
inline constexpr double piHalfPartThreeDouble = 6.12323399573676604e-17;

// Degree-7 Remez minimax coefficients for float sin(r) = r + r^3 * (s1 + s2*r^2 + s3*r^4) on [-pi/4, pi/4]
// (maximum approximation error 1.79e-9, exact sin(0) = 0).
inline constexpr float sineCoefficientOneFloat = -1.66666506692941724e-01f;
inline constexpr float sineCoefficientTwoFloat = 8.33197866315709031e-03f;
inline constexpr float sineCoefficientThreeFloat = -1.94956362376692979e-04f;

// Degree-8 Remez minimax coefficients for float cos(r) = 1 - 0.5*r^2 + r^4 * (c2 + c3*r^2 + c4*r^4) on [-pi/4, pi/4]
// (maximum approximation error 5.98e-10, exact cos(0) = 1).
inline constexpr float cosineCoefficientTwoFloat = 4.16666644099244338e-02f;
inline constexpr float cosineCoefficientThreeFloat = -1.38882017339365949e-03f;
inline constexpr float cosineCoefficientFourFloat = 2.45269251462118143e-05f;

// Degree-11 Remez minimax coefficients for double sin(r) = r + r^3 * (s1 + s2*r^2 + s3*r^4 + s4*r^6 + s5*r^8)
// on [-pi/4, pi/4] (maximum approximation error 2.20e-15, exact sin(0) = 0).
inline constexpr double sineCoefficientOneDouble = -1.66666666666060864e-01;
inline constexpr double sineCoefficientTwoDouble = 8.33333332192851862e-03;
inline constexpr double sineCoefficientThreeDouble = -1.98412623681031025e-04;
inline constexpr double sineCoefficientFourDouble = 2.75550993096339531e-06;
inline constexpr double sineCoefficientFiveDouble = -2.47454865322637816e-08;

// Degree-12 Remez minimax coefficients for double cos(r) = 1 - 0.5*r^2 + r^4 * (c2 + c3*r^2 + c4*r^4 + c5*r^6 + c6*r^8)
// on [-pi/4, pi/4] (maximum approximation error 7.71e-17, exact cos(0) = 1).
inline constexpr double cosineCoefficientTwoDouble = 4.16666666666022575e-02;
inline constexpr double cosineCoefficientThreeDouble = -1.38888888782743745e-03;
inline constexpr double cosineCoefficientFourDouble = 2.48015809716876742e-05;
inline constexpr double cosineCoefficientFiveDouble = -2.75555671337046249e-07;
inline constexpr double cosineCoefficientSixDouble = 2.06477380348638313e-09;

// Quadrant angle constants and tan(pi/8) = sqrt(2) - 1 threshold for two-argument arc tangent.
inline constexpr float piFloat = 3.14159265358979323846f;
inline constexpr float piHalfFloat = 1.57079632679489661923f;
inline constexpr float piFourthFloat = 0.78539816339744830962f;
inline constexpr float tangentPiEighthFloat = 0.41421356237309504880f;
inline constexpr float halfMaximumFiniteFloat = 1.70141173319264429906e+38f;

inline constexpr double piDouble = 3.1415926535897932384626433832795;
inline constexpr double piHalfDouble = 1.5707963267948966192313216916398;
inline constexpr double piFourthDouble = 0.7853981633974483096156608458199;
inline constexpr double tangentPiEighthDouble = 0.4142135623730950488016887242097;
inline constexpr double halfMaximumFiniteDouble = 8.9884656743115795386465259539451e+307;

// Degree-9 Remez minimax coefficients for atan(v) = v + v^3 * (a1 + a2*v^2 + a3*v^4 + a4*v^6)
// on |v| <= sqrt(2) - 1 (maximum approximation error 4.94e-9 in both float and double, exact atan(0) = 0).
inline constexpr double arcTangentCoefficientOne = -3.33327566694303690e-01;
inline constexpr double arcTangentCoefficientTwo = 1.99718793146637319e-01;
inline constexpr double arcTangentCoefficientThree = -1.38244538292552538e-01;
inline constexpr double arcTangentCoefficientFour = 7.90259837080895533e-02;

// 1152-bit binary expansion of 2/pi (in 32-bit big-endian limbs starting at bit -1) for bit-exact
// Payne-Hanek range reduction of arbitrary huge finite angles |angle| >= 2e8 rad (Payne & Hanek 1983).
inline constexpr std::array<std::uint32_t, 36U> twoOverPiBinaryWords{
    0xA2F9836EU, 0x4E441529U, 0xFC2757D1U, 0xF534DDC0U, 0xDB629599U, 0x3C439041U, 0xFE5163ABU, 0xDEBBC561U, 0xB7246E3AU,
    0x424DD2E0U, 0x06492EEAU, 0x09D1921CU, 0xFE1DEB1CU, 0xB129A73EU, 0xE88235F5U, 0x2EBB4484U, 0xE99C7026U, 0xB45F7E41U,
    0x3991D639U, 0x835339F4U, 0x9C845F8BU, 0xBDF9283BU, 0x1FF897FFU, 0xDE05980FU, 0xEF2F118BU, 0x5A0A6D1FU, 0x6D367ECFU,
    0x27CB09B7U, 0x4F463F66U, 0x9E5FEA2DU, 0x7527BAC7U, 0xEBE5F17BU, 0x3D0739F7U, 0x8A5292EAU, 0x6BFB5FB1U, 0x1F8D5D08U,
};

} // namespace derivean::engine::fastMathematics::constants
