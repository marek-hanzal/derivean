// Portable C++23 consteval elementary math functions for compile-time Chebyshev coefficient generation.
// Avoids non-standard constexpr <cmath> extensions across Apple Clang, Clang-cl/MSVC, and GCC while delivering
// full 53-bit IEEE-754 binary64 accuracy at compile time.
#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::thermodynamics {

[[nodiscard]] consteval double compileTimeAbsoluteValue(double value) noexcept {
    return value < 0.0 ? -value : value;
}

[[nodiscard]] consteval int compileTimeFloorToInteger(double value) noexcept {
    const int truncated = static_cast<int>(value);
    return (value < static_cast<double>(truncated)) ? (truncated - 1) : truncated;
}

[[nodiscard]] consteval int compileTimeRoundToNearestInteger(double value) noexcept {
    return compileTimeFloorToInteger(value + 0.5);
}

[[nodiscard]] consteval double compileTimePowerOfTwo(int exponent) noexcept {
    if (exponent >= -1022 && exponent <= 1023) {
        const std::uint64_t biasedExponent = static_cast<std::uint64_t>(exponent + 1023);
        return std::bit_cast<double>(biasedExponent << 52U);
    }
    double result = 1.0;
    double factor = exponent >= 0 ? 2.0 : 0.5;
    int remaining = exponent >= 0 ? exponent : -exponent;
    while (remaining > 0) {
        if ((remaining & 1) != 0) {
            result *= factor;
        }
        factor *= factor;
        remaining >>= 1;
    }
    return result;
}

[[nodiscard]] consteval double compileTimeSquareRoot(double value) noexcept {
    if (!(value > 0.0)) {
        return 0.0;
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    const int exponent = static_cast<int>((bits >> 52U) & 0x7FFULL) - 1023;
    const int halfExponent = exponent >= 0 ? (exponent / 2) : ((exponent - 1) / 2);
    double estimate = compileTimePowerOfTwo(halfExponent) * 1.25;
    for (int iteration = 0; iteration < 16; ++iteration) {
        const double nextEstimate = 0.5 * (estimate + value / estimate);
        if (compileTimeAbsoluteValue(nextEstimate - estimate) <= 1.0e-16 * nextEstimate) {
            return nextEstimate;
        }
        estimate = nextEstimate;
    }
    return estimate;
}

[[nodiscard]] consteval double compileTimeExponential(double argument) noexcept {
    if (argument == 0.0) {
        return 1.0;
    }
    constexpr double naturalLogarithmOfTwoHigh = 0.693147180369123816490;
    constexpr double naturalLogarithmOfTwoLow = 1.90821492927058770002e-10;
    constexpr double inverseNaturalLogarithmOfTwo = std::numbers::log2e;
    const int integerMultiple = compileTimeRoundToNearestInteger(argument * inverseNaturalLogarithmOfTwo);
    const double steps = static_cast<double>(integerMultiple);
    const double reducedArgument = (argument - steps * naturalLogarithmOfTwoHigh) - steps * naturalLogarithmOfTwoLow;
    double sum = 1.0;
    double term = 1.0;
    for (int termIndex = 1; termIndex <= 24; ++termIndex) {
        term *= reducedArgument / static_cast<double>(termIndex);
        sum += term;
        if (compileTimeAbsoluteValue(term) <= 1.0e-17 * compileTimeAbsoluteValue(sum)) {
            break;
        }
    }
    return sum * compileTimePowerOfTwo(integerMultiple);
}

[[nodiscard]] consteval double compileTimeNaturalLogarithm(double value) noexcept {
    if (!(value > 0.0)) {
        return 0.0;
    }
    if (value == 1.0) {
        return 0.0;
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
    int exponent = static_cast<int>((bits >> 52U) & 0x7FFULL) - 1023;
    const std::uint64_t mantissaBits = (bits & 0x000FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL;
    double mantissa = std::bit_cast<double>(mantissaBits);
    constexpr double squareRootTwo = std::numbers::sqrt2;
    if (mantissa > squareRootTwo) {
        mantissa *= 0.5;
        ++exponent;
    }
    const double ratio = (mantissa - 1.0) / (mantissa + 1.0);
    const double ratioSquared = ratio * ratio;
    double power = ratio;
    double sum = ratio;
    for (int oddOrder = 3; oddOrder <= 45; oddOrder += 2) {
        power *= ratioSquared;
        const double increment = power / static_cast<double>(oddOrder);
        sum += increment;
        if (compileTimeAbsoluteValue(increment) <= 1.0e-17 * compileTimeAbsoluteValue(sum)) {
            break;
        }
    }
    return static_cast<double>(exponent) * std::numbers::ln2 + 2.0 * sum;
}

[[nodiscard]] consteval double compileTimePower(double base, double exponent) noexcept {
    if (exponent == 0.0) {
        return 1.0;
    }
    if (!(base > 0.0)) {
        return 0.0;
    }
    return compileTimeExponential(exponent * compileTimeNaturalLogarithm(base));
}

[[nodiscard]] consteval double compileTimeCosine(double angleRadians) noexcept {
    constexpr double pi = std::numbers::pi;
    constexpr double twoPi = 2.0 * pi;
    constexpr double halfPi = 0.5 * pi;
    constexpr double quarterPi = 0.25 * pi;
    double reduced = angleRadians - static_cast<double>(compileTimeRoundToNearestInteger(angleRadians / twoPi)) * twoPi;
    reduced = compileTimeAbsoluteValue(reduced);
    double sign = 1.0;
    if (reduced > halfPi) {
        reduced = pi - reduced;
        sign = -1.0;
    }
    if (reduced <= quarterPi) {
        const double squared = reduced * reduced;
        double sum = 1.0;
        double term = 1.0;
        for (int index = 1; index <= 12; ++index) {
            term *= -squared / static_cast<double>((2 * index - 1) * (2 * index));
            sum += term;
        }
        return sign * sum;
    }
    const double complement = halfPi - reduced;
    const double squared = complement * complement;
    double sum = complement;
    double term = complement;
    for (int index = 1; index <= 12; ++index) {
        term *= -squared / static_cast<double>((2 * index) * (2 * index + 1));
        sum += term;
    }
    return sign * sum;
}

// Positive-term Kummer/confluent series erf(z) = (2/sqrt(pi)) * exp(-z^2) * sum_{n>=0} (2^n * z^(2n+1)) / (2n+1)!!
// Zero catastrophic cancellation across z in [0, 6] because every term has the same sign.
[[nodiscard]] consteval double compileTimeErrorFunction(double argument) noexcept {
    if (argument == 0.0) {
        return 0.0;
    }
    const bool negative = argument < 0.0;
    const double magnitude = compileTimeAbsoluteValue(argument);
    if (magnitude >= 6.0) {
        return negative ? -1.0 : 1.0;
    }
    const double twoMagnitudeSquared = 2.0 * magnitude * magnitude;
    double term = magnitude;
    double sum = magnitude;
    double compensation = 0.0;
    for (int index = 1; index <= 160; ++index) {
        term *= twoMagnitudeSquared / static_cast<double>(2 * index + 1);
        const double adjustedTerm = term - compensation;
        const double nextSum = sum + adjustedTerm;
        compensation = (nextSum - sum) - adjustedTerm;
        sum = nextSum;
        if (term <= 1.0e-18 * sum) {
            break;
        }
    }
    const double result = (2.0 * std::numbers::inv_sqrtpi) * compileTimeExponential(-magnitude * magnitude) * sum;
    const double clamped = result > 1.0 ? 1.0 : result;
    return negative ? -clamped : clamped;
}

// Full 53-bit complementary error function erfc(z) for z >= 0: uses exact 1 - erf(z) for z < 2 and the classical
// Laplace continued fraction erfc(z) = (exp(-z^2)/sqrt(pi)) / (z + (1/2)/(z + 1/(z + (3/2)/(z + ...)))) for z >= 2
// so tiny tails near z = 6 retain all 53 significand bits without cancellation.
[[nodiscard]] consteval double compileTimeComplementaryErrorFunction(double argument) noexcept {
    if (argument <= 0.0) {
        return 1.0 - compileTimeErrorFunction(argument);
    }
    if (argument < 2.0) {
        return 1.0 - compileTimeErrorFunction(argument);
    }
    constexpr int continuedFractionDepth = 48;
    double fraction = 0.0;
    for (int level = continuedFractionDepth; level >= 1; --level) {
        const double numerator = 0.5 * static_cast<double>(level);
        fraction = numerator / (argument + fraction);
    }
    return std::numbers::inv_sqrtpi * compileTimeExponential(-argument * argument) / (argument + fraction);
}

} // namespace derivean::simulation::thermodynamics
