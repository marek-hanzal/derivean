// Unified L1-resident consteval Chebyshev elementary functions: erf(z), exp(x), log1p(x), log(x), and x^0.60.
// Replaces 26.6 KB of runtime-initialized tables with 1,280 bytes of consteval .rodata (< 1e-15).
// See Clenshaw (1955) and Mason & Handscomb (2003) in docs/credits.md.
#pragma once

#include "thermodynamics/fn/ChebyshevApproximation.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::thermodynamics {
namespace detail {

inline constexpr double twoOverSquareRootPi = 2.0 * std::numbers::inv_sqrtpi;

// On [0, 1], erf(z) = z * (2/sqrt(pi) - z^2 * Q(z^2)) in 96 B (deg-11 Estrin, < 3e-16 down to subnormals).
inline constexpr ChebyshevPolynomial<11U> errorFunctionUnitTailChebyshev =
    buildChebyshevEstrinPolynomial<11U>(0.0, 1.0, [](double argumentSquared) consteval noexcept {
        if (argumentSquared < 1.0e-12) {
            return twoOverSquareRootPi * ((1.0 / 3.0) - argumentSquared * (0.1 - argumentSquared / 42.0));
        }
        const double argument = compileTimeSquareRoot(argumentSquared);
        return (twoOverSquareRootPi - compileTimeErrorFunction(argument) / argument) / argumentSquared;
    });

// All-Estrin erfc(z) panels: [1, 4] in 6 width-0.5 deg-12 panels (624 B) + [4, 6] in 2 width-1.0 deg-13 panels (224 B).
// Total erf footprint = 944 B (< 1 KB); max absolute error < 7e-16 and relative error < 8e-16 across (-inf, +inf).
inline constexpr PiecewiseChebyshevTable<6U, 12U> complementaryErrorFunctionMidPanels =
    buildPiecewiseChebyshevEstrinTable<6U, 12U>(1.0, 4.0, [](double argument) consteval noexcept {
        return compileTimeComplementaryErrorFunction(argument);
    });

inline constexpr PiecewiseChebyshevTable<2U, 13U> complementaryErrorFunctionTailPanels =
    buildPiecewiseChebyshevEstrinTable<2U, 13U>(4.0, 6.0, [](double argument) consteval noexcept {
        return compileTimeComplementaryErrorFunction(argument);
    });

// Degree-10 (88 B, < 2e-16) and degree-6 (56 B, < 5.3e-10) Chebyshev exp(r) polynomials on [-ln(2)/2, +ln(2)/2].
inline constexpr double halfNaturalLogarithmOfTwo = 0.5 * std::numbers::ln2;
inline constexpr ChebyshevPolynomial<10U> reducedExponentialChebyshev = buildChebyshevEstrinPolynomial<10U>(
    -halfNaturalLogarithmOfTwo, halfNaturalLogarithmOfTwo, [](double reducedArgument) consteval noexcept {
        return compileTimeExponential(reducedArgument);
    });

inline constexpr ChebyshevPolynomial<6U> reducedCompactExponentialChebyshev = buildChebyshevEstrinPolynomial<6U>(
    -halfNaturalLogarithmOfTwo, halfNaturalLogarithmOfTwo, [](double reducedArgument) consteval noexcept {
        return compileTimeExponential(reducedArgument);
    });

// Cody-Waite high/low split of ln(2) so x - k * ln(2) retains > 65 bits of accuracy across |x| <= 700.
inline constexpr double naturalLogarithmOfTwoHigh = 0.693147180369123816490;
inline constexpr double naturalLogarithmOfTwoLow = 1.90821492927058770002e-10;
inline constexpr double inverseNaturalLogarithmOfTwo = std::numbers::log2e;

// Degree-6 odd Chebyshev polynomial for atanh(t)/t = sum_{k>=0} t^(2k)/(2k+1) on w = t^2 in [0, 0.03] (< 2.8e-16,
// 56 bytes). Shared identically by evaluateChebyshevLogarithmOnePlus and evaluateChebyshevNaturalLogarithm.
inline constexpr ChebyshevPolynomial<6U> reducedLogarithmOddChebyshev =
    buildChebyshevEstrinPolynomial<6U>(0.0, 0.03, [](double argumentSquared) consteval noexcept {
        double sum = 1.0;
        double power = 1.0;
        for (int index = 1; index <= 14; ++index) {
            power *= argumentSquared;
            sum += power / static_cast<double>(2 * index + 1);
        }
        return sum;
    });

// Exact 2^(3*r/5) multipliers for Euclidean mod-5 exponent reduction of value^0.60 (40 bytes).
inline constexpr std::array<double, 5U> threeFifthsPowerResidueMultipliers{{
    1.0,
    compileTimePower(2.0, 0.6),
    compileTimePower(2.0, 1.2),
    compileTimePower(2.0, 1.8),
    compileTimePower(2.0, 2.4),
}};

// Degree-11 Chebyshev polynomial for s^1.20 on s = sqrt(mantissa) in [1, sqrt(2)] (96 bytes, < 2.5e-15).
inline constexpr ChebyshevPolynomial<11U> mantissaThreeFifthsChebyshev =
    buildChebyshevEstrinPolynomial<11U>(1.0, std::numbers::sqrt2, [](double rootMantissa) consteval noexcept {
        return compileTimePower(rootMantissa, 1.2);
    });

} // namespace detail

inline constexpr std::size_t errorFunctionChebyshevTableBytes =
    sizeof(detail::errorFunctionUnitTailChebyshev.coefficients) +
    sizeof(detail::complementaryErrorFunctionMidPanels.panelCoefficients) +
    sizeof(detail::complementaryErrorFunctionTailPanels.panelCoefficients);
inline constexpr std::size_t exponentialChebyshevTableBytes =
    sizeof(detail::reducedExponentialChebyshev.coefficients) +
    sizeof(detail::reducedCompactExponentialChebyshev.coefficients);
inline constexpr std::size_t logarithmChebyshevTableBytes = sizeof(detail::reducedLogarithmOddChebyshev.coefficients);
inline constexpr std::size_t threeFifthsPowerChebyshevTableBytes =
    sizeof(detail::threeFifthsPowerResidueMultipliers) + sizeof(detail::mantissaThreeFifthsChebyshev.coefficients);
inline constexpr std::size_t elementaryChebyshevTableBytes =
    errorFunctionChebyshevTableBytes + exponentialChebyshevTableBytes + logarithmChebyshevTableBytes +
    threeFifthsPowerChebyshevTableBytes;

static_assert(errorFunctionChebyshevTableBytes < 1024U, "Error function Chebyshev table must stay under 1 KB");
static_assert(elementaryChebyshevTableBytes < 2048U, "Elementary Chebyshev tables must stay under 2 KB");

// Unified < 1 KB consteval piecewise Chebyshev erf(z) on (-inf, +inf): exact +-1.0 for |z| >= 6.0, < 1e-15 max
// absolute and relative error across the entire real line, NaN-preserving.
[[nodiscard]] inline double evaluateChebyshevErrorFunction(double argument) noexcept {
    if (!(argument > -6.0 && argument < 6.0)) {
        if (argument >= 6.0) {
            return 1.0;
        }
        if (argument <= -6.0) {
            return -1.0;
        }
        return argument;
    }
    const double magnitude = std::abs(argument);
    if (magnitude <= 1.0) {
        const double argumentSquared = magnitude * magnitude;
        const double tailValue = evaluateChebyshevPolynomial(detail::errorFunctionUnitTailChebyshev, argumentSquared);
        return argument * std::fma(-argumentSquared, tailValue, detail::twoOverSquareRootPi);
    }
    const double complementaryValue =
        (magnitude < 4.0) ? evaluatePiecewiseChebyshevTable(detail::complementaryErrorFunctionMidPanels, magnitude)
                          : evaluatePiecewiseChebyshevTable(detail::complementaryErrorFunctionTailPanels, magnitude);
    return std::copysign(1.0 - complementaryValue, argument);
}

namespace detail {

template <std::size_t PolynomialDegree>
[[nodiscard]] inline double evaluateBoundedExponentialCore(const ChebyshevPolynomial<PolynomialDegree>& polynomial,
                                                           double boundedExponent) noexcept {
    const double roundedSteps = std::rint(boundedExponent * inverseNaturalLogarithmOfTwo);
    const int integerSteps = static_cast<int>(roundedSteps);
    double reducedArgument = std::fma(-roundedSteps, naturalLogarithmOfTwoHigh, boundedExponent);
    reducedArgument = std::fma(-roundedSteps, naturalLogarithmOfTwoLow, reducedArgument);
    const double polynomialValue = evaluateChebyshevPolynomial(polynomial, reducedArgument);
    const std::uint64_t scaleBits = static_cast<std::uint64_t>(integerSteps + 1023) << 52U;
    return polynomialValue * std::bit_cast<double>(scaleBits);
}

} // namespace detail

// Cody-Waite range reduction + 88-byte consteval degree-10 Chebyshev exp(x) (< 2 ULP across [-700, 700]).
// Falls back to std::exp outside [-700, 700] for exact IEEE-754 subnormal, infinity, and NaN semantics.
[[nodiscard]] inline double evaluateChebyshevExponential(double exponent) noexcept {
    if (!(exponent >= -700.0 && exponent <= 700.0)) {
        return std::exp(exponent);
    }
    return detail::evaluateBoundedExponentialCore(detail::reducedExponentialChebyshev, exponent);
}

// Leaf branch-free degree-6 Chebyshev exp(x) (< 5.3e-10 relative error) for callers whose argument is guaranteed in
// [-700, 700] (e.g., clamped compaction exponents feeding float32 outputs), avoiding cold libm call register spills.
[[nodiscard]] inline double evaluateChebyshevCompactExponentialBounded(double boundedExponent) noexcept {
    return detail::evaluateBoundedExponentialCore(detail::reducedCompactExponentialChebyshev, boundedExponent);
}

namespace detail {

[[nodiscard]] inline double evaluateReducedPositiveLogarithm(double positiveValue, double extraSmallTerm) noexcept {
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(positiveValue);
    int exponent = static_cast<int>((bits >> 52U) & 0x7FFULL) - 1023;
    const std::uint64_t mantissaBits = (bits & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL;
    double mantissa = std::bit_cast<double>(mantissaBits);
    if (mantissa > std::numbers::sqrt2) {
        mantissa *= 0.5;
        ++exponent;
    }
    const double transformed = (mantissa - 1.0) / (mantissa + 1.0);
    const double transformedSquared = transformed * transformed;
    const double oddFactor = evaluateChebyshevPolynomial(reducedLogarithmOddChebyshev, transformedSquared);
    const double mantissaLogarithm = std::fma(2.0 * transformed, oddFactor, extraSmallTerm);
    const double exponentDouble = static_cast<double>(exponent);
    return std::fma(exponentDouble, naturalLogarithmOfTwoHigh,
                    std::fma(exponentDouble, naturalLogarithmOfTwoLow, mantissaLogarithm));
}

} // namespace detail

// Exact TwoSum + 56-byte consteval degree-6 odd Chebyshev log1p(x) for x >= 0 (< 2 ULP across [0, 1e300]).
// Falls back to std::log1p outside [0, 1e300] for exact IEEE-754 edge-case semantics.
[[nodiscard]] inline double evaluateChebyshevLogarithmOnePlus(double argument) noexcept {
    if (!(argument >= 0.0 && argument <= 1.0e300)) {
        return std::log1p(argument);
    }
    if (argument <= 0.35) {
        const double transformed = argument / (2.0 + argument);
        const double transformedSquared = transformed * transformed;
        const double oddFactor = evaluateChebyshevPolynomial(detail::reducedLogarithmOddChebyshev, transformedSquared);
        return (2.0 * transformed) * oddFactor;
    }
    const double shifted = 1.0 + argument;
    const double virtualTerm = shifted - 1.0;
    const double lowCorrection = (1.0 - (shifted - virtualTerm)) + (argument - virtualTerm);
    return detail::evaluateReducedPositiveLogarithm(shifted, lowCorrection / shifted);
}

// 56-byte consteval Chebyshev natural logarithm ln(x) (< 2 ULP across [1e-300, 1e300]), reusing the log1p table.
[[nodiscard]] inline double evaluateChebyshevNaturalLogarithm(double value) noexcept {
    if (!(value >= 1.0e-300 && value <= 1.0e300)) {
        return std::log(value);
    }
    return detail::evaluateReducedPositiveLogarithm(value, 0.0);
}

// Exact IEEE-754 exponent mod-5 split + 136-byte consteval Chebyshev evaluation of value^0.60 (< 2 ULP).
[[nodiscard]] inline double evaluateChebyshevThreeFifthsPower(double value) noexcept {
    if (!(value >= 1.0e-300 && value <= 1.0e300)) {
        return std::pow(value, 0.60);
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const int binaryExponent = static_cast<int>((bits >> 52U) & 0x7FFULL) - 1023;
    const std::uint64_t mantissaBits = (bits & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL;
    const double mantissa = std::bit_cast<double>(mantissaBits);
    int quotient = binaryExponent / 5;
    int remainder = binaryExponent - 5 * quotient;
    if (remainder < 0) {
        remainder += 5;
        --quotient;
    }
    const double rootMantissa = std::sqrt(mantissa);
    const double mantissaPower = evaluateChebyshevPolynomial(detail::mantissaThreeFifthsChebyshev, rootMantissa);
    const std::uint64_t powerOfTwoBits = static_cast<std::uint64_t>(3 * quotient + 1023) << 52U;
    return std::bit_cast<double>(powerOfTwoBits) *
           detail::threeFifthsPowerResidueMultipliers[static_cast<std::size_t>(remainder)] * mantissaPower;
}

} // namespace derivean::simulation::thermodynamics
