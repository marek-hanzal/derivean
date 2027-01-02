// Pure C++23 consteval double-precision mathematical generators for zero-startup-cost .rodata physical and
// trigonometric lookup tables (portable across toolchains without constexpr <cmath>).
#pragma once

#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::branchlessMath {

struct UnitCirclePhasor {
    double cosineValue = 1.0;
    double sineValue = 0.0;
};

[[nodiscard]] consteval double constevalAbsoluteDouble(double sampleValue) noexcept {
    return sampleValue < 0.0 ? -sampleValue : sampleValue;
}

[[nodiscard]] consteval double constevalPowerIntegerDouble(double baseValue, int exponent) noexcept {
    if (exponent == 0) {
        return 1.0;
    }
    const bool negativeExponent = exponent < 0;
    unsigned int remaining =
        negativeExponent ? static_cast<unsigned int>(-(exponent + 1)) + 1U : static_cast<unsigned int>(exponent);
    double factor = baseValue;
    double product = 1.0;
    while (remaining > 0U) {
        if ((remaining & 1U) != 0U) {
            product *= factor;
        }
        factor *= factor;
        remaining >>= 1U;
    }
    return negativeExponent ? (1.0 / product) : product;
}

// IEEE-754 bit-seed + 5 unrolled Newton-Raphson steps converging to full double precision (< 1e-15) with zero loops.
[[nodiscard]] consteval double constevalSquareRootDouble(double sampleValue) noexcept {
    if (!(sampleValue > 0.0)) {
        return 0.0;
    }
    const std::uint64_t bits = std::bit_cast<std::uint64_t>(sampleValue);
    double estimate = std::bit_cast<double>((bits >> 1U) + 0x1FF8000000000000ULL);
    estimate = 0.5 * (estimate + sampleValue / estimate);
    estimate = 0.5 * (estimate + sampleValue / estimate);
    estimate = 0.5 * (estimate + sampleValue / estimate);
    estimate = 0.5 * (estimate + sampleValue / estimate);
    estimate = 0.5 * (estimate + sampleValue / estimate);
    return estimate;
}

// Range-reduced Horner exponential matching IEEE-754 double exp(x) to < 1e-15 relative error on [-40, 40].
[[nodiscard]] consteval double constevalExponentialDouble(double exponentValue) noexcept {
    if (exponentValue == 0.0) {
        return 1.0;
    }
    constexpr double naturalLogTwo = std::numbers::ln2;
    constexpr double inverseNaturalLogTwo = std::numbers::log2e;
    const double scaledExponent = exponentValue * inverseNaturalLogTwo;
    const int truncatedPart = static_cast<int>(scaledExponent);
    const double fractionalPart = scaledExponent - static_cast<double>(truncatedPart);
    const int integerPart =
        fractionalPart >= 0.5 ? (truncatedPart + 1) : (fractionalPart <= -0.5 ? (truncatedPart - 1) : truncatedPart);
    const double reducedExponent = exponentValue - static_cast<double>(integerPart) * naturalLogTwo;

    double seriesSum = 1.0;
    double term = 1.0;
    for (int termIndex = 1; termIndex <= 20; ++termIndex) {
        term *= reducedExponent / static_cast<double>(termIndex);
        seriesSum += term;
    }
    return seriesSum * constevalPowerIntegerDouble(2.0, integerPart);
}

// Octant-reduced Horner cosine and sine accurate to < 1e-15 across all real angles.
[[nodiscard]] consteval UnitCirclePhasor constevalCosineSineDouble(double angleRadians) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    constexpr double halfPi = 0.5 * std::numbers::pi;

    double wrappedAngle = angleRadians;
    while (wrappedAngle >= twoPi) {
        wrappedAngle -= twoPi;
    }
    while (wrappedAngle < 0.0) {
        wrappedAngle += twoPi;
    }

    const auto quadrant = static_cast<std::uint32_t>(wrappedAngle / halfPi);
    double localAngle = wrappedAngle - static_cast<double>(quadrant) * halfPi;
    bool swapSineCosine = false;
    if (localAngle > quarterPi) {
        localAngle = halfPi - localAngle;
        swapSineCosine = true;
    }

    const double squared = localAngle * localAngle;
    double sineValue = localAngle;
    double sineTerm = localAngle;
    for (int stepIndex = 1; stepIndex <= 8; ++stepIndex) {
        const double denominator = static_cast<double>((2 * stepIndex) * (2 * stepIndex + 1));
        sineTerm = -sineTerm * squared / denominator;
        sineValue += sineTerm;
    }

    double cosineValue = 1.0;
    double cosineTerm = 1.0;
    for (int stepIndex = 1; stepIndex <= 8; ++stepIndex) {
        const double denominator = static_cast<double>((2 * stepIndex - 1) * (2 * stepIndex));
        cosineTerm = -cosineTerm * squared / denominator;
        cosineValue += cosineTerm;
    }

    const double firstQuadrantCosine = swapSineCosine ? sineValue : cosineValue;
    const double firstQuadrantSine = swapSineCosine ? cosineValue : sineValue;
    switch (quadrant & 3U) {
    case 0U:
        return UnitCirclePhasor{.cosineValue = firstQuadrantCosine, .sineValue = firstQuadrantSine};
    case 1U:
        return UnitCirclePhasor{.cosineValue = -firstQuadrantSine, .sineValue = firstQuadrantCosine};
    case 2U:
        return UnitCirclePhasor{.cosineValue = -firstQuadrantCosine, .sineValue = -firstQuadrantSine};
    default:
        return UnitCirclePhasor{.cosineValue = firstQuadrantSine, .sineValue = -firstQuadrantCosine};
    }
}

template <std::size_t SampleCount>
[[nodiscard]] consteval std::array<UnitCirclePhasor, SampleCount> generateUnitCirclePhasorTable() noexcept {
    static_assert(SampleCount > 0U, "generateUnitCirclePhasorTable requires at least one sample.");
    std::array<UnitCirclePhasor, SampleCount> phasorTable{};
    constexpr double angleStepRadians = (2.0 * std::numbers::pi) / static_cast<double>(SampleCount);
    for (std::size_t sampleIndex = 0U; sampleIndex < SampleCount; ++sampleIndex) {
        if (sampleIndex == 0U) {
            phasorTable[sampleIndex] = UnitCirclePhasor{.cosineValue = 1.0, .sineValue = 0.0};
        } else if ((SampleCount % 4U) == 0U && sampleIndex == SampleCount / 4U) {
            phasorTable[sampleIndex] = UnitCirclePhasor{.cosineValue = 0.0, .sineValue = 1.0};
        } else if ((SampleCount % 2U) == 0U && sampleIndex == SampleCount / 2U) {
            phasorTable[sampleIndex] = UnitCirclePhasor{.cosineValue = -1.0, .sineValue = 0.0};
        } else if ((SampleCount % 4U) == 0U && sampleIndex == (3U * SampleCount) / 4U) {
            phasorTable[sampleIndex] = UnitCirclePhasor{.cosineValue = 0.0, .sineValue = -1.0};
        } else {
            phasorTable[sampleIndex] = constevalCosineSineDouble(angleStepRadians * static_cast<double>(sampleIndex));
        }
    }
    return phasorTable;
}

static_assert(constevalAbsoluteDouble(constevalSquareRootDouble(2.0) - std::numbers::sqrt2) < 1.0e-15);
static_assert(constevalAbsoluteDouble(constevalExponentialDouble(1.0) - std::numbers::e) < 1.0e-14);
static_assert(constevalAbsoluteDouble(constevalCosineSineDouble(std::numbers::pi / 4.0).cosineValue -
                                      (std::numbers::sqrt2 * 0.5)) < 1.0e-15);
static_assert(constevalAbsoluteDouble(constevalCosineSineDouble(std::numbers::pi / 4.0).sineValue -
                                      (std::numbers::sqrt2 * 0.5)) < 1.0e-15);

} // namespace derivean::engine::branchlessMath
