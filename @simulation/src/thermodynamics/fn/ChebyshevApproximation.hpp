// Cohesive 1D Chebyshev polynomial and piecewise-panel toolkit (~253 lines): compile-time DCT-II/monomial builders,
// scalar FMA Clenshaw, parallel Estrin, NaN-safe uniform panel locator, and Google Highway SIMD Estrin evaluation
// (Clenshaw 1955; Mason & Handscomb 2003; docs/credits.md).
#pragma once

#include "thermodynamics/fn/CompileTimeElementaryMath.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::thermodynamics {

template <std::size_t PolynomialDegree> struct ChebyshevPolynomial {
    std::array<double, PolynomialDegree + 1U> coefficients{};
    double lowerBound = 0.0;
    double upperBound = 1.0;
    double midpoint = 0.5;
    double inverseHalfSpan = 2.0;
};

template <std::size_t PanelCount, std::size_t PolynomialDegree> struct PiecewiseChebyshevTable {
    std::array<std::array<double, PolynomialDegree + 1U>, PanelCount> panelCoefficients{};
    double lowerBound = 0.0;
    double upperBound = 1.0;
    double panelWidth = 1.0;
    double inversePanelWidth = 1.0;
};

// Generates 1D Chebyshev expansion coefficients via exact DCT-II projection at Chebyshev roots of T_{N+1}(u).
// Stores coefficients[0] = 0.5 * rawLeadingCoefficient so p(u) = coefficients[0] + sum_{j=1}^N coefficients[j] *
// T_j(u).
template <std::size_t PolynomialDegree, typename FunctionType>
[[nodiscard]] consteval std::array<double, PolynomialDegree + 1U> buildChebyshevCoefficientArray(
    double lowerBound, double upperBound, FunctionType&& function) noexcept {
    constexpr std::size_t nodeCount = PolynomialDegree + 1U;
    constexpr double pi = std::numbers::pi;
    const double midpoint = 0.5 * (lowerBound + upperBound);
    const double halfSpan = 0.5 * (upperBound - lowerBound);
    const double scale = 2.0 / static_cast<double>(nodeCount);
    const double angleStep = pi / static_cast<double>(2U * nodeCount);

    std::array<double, nodeCount> samples{};
    for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
        const double chebyshevNode = compileTimeCosine(static_cast<double>(2U * nodeIndex + 1U) * angleStep);
        samples[nodeIndex] = function(midpoint + halfSpan * chebyshevNode);
    }

    std::array<double, nodeCount> coefficients{};
    for (std::size_t degreeIndex = 0U; degreeIndex < nodeCount; ++degreeIndex) {
        double innerSum = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < nodeCount; ++nodeIndex) {
            const double angle =
                static_cast<double>(degreeIndex) * static_cast<double>(2U * nodeIndex + 1U) * angleStep;
            innerSum += samples[nodeIndex] * compileTimeCosine(angle);
        }
        const double rawCoefficient = scale * innerSum;
        coefficients[degreeIndex] = (degreeIndex == 0U) ? (0.5 * rawCoefficient) : rawCoefficient;
    }
    return coefficients;
}

// Exact compile-time basis conversion from Chebyshev series c_0 + sum_{j=1}^N c_j * T_j(u) to monomial coefficients
// sum_{k=0}^N a_k * u^k for O(log2 N)-depth parallel Estrin FMA evaluation on wide out-of-order FP pipelines.
template <std::size_t PolynomialDegree>
[[nodiscard]] consteval std::array<double, PolynomialDegree + 1U> convertChebyshevToMonomial(
    const std::array<double, PolynomialDegree + 1U>& chebyshevCoefficients) noexcept {
    constexpr std::size_t termCount = PolynomialDegree + 1U;
    std::array<double, termCount> previousTwo{};
    std::array<double, termCount> previousOne{};
    std::array<double, termCount> monomial{};
    previousTwo[0U] = 1.0;
    monomial[0U] = chebyshevCoefficients[0U];
    if constexpr (PolynomialDegree >= 1U) {
        previousOne[1U] = 1.0;
        monomial[1U] = chebyshevCoefficients[1U];
    }
    for (std::size_t degreeIndex = 2U; degreeIndex < termCount; ++degreeIndex) {
        std::array<double, termCount> currentBasis{};
        for (std::size_t powerIndex = 1U; powerIndex <= degreeIndex; ++powerIndex) {
            currentBasis[powerIndex] += 2.0 * previousOne[powerIndex - 1U];
        }
        for (std::size_t powerIndex = 0U; powerIndex < degreeIndex; ++powerIndex) {
            currentBasis[powerIndex] -= previousTwo[powerIndex];
        }
        for (std::size_t powerIndex = 0U; powerIndex <= degreeIndex; ++powerIndex) {
            monomial[powerIndex] += chebyshevCoefficients[degreeIndex] * currentBasis[powerIndex];
        }
        previousTwo = previousOne;
        previousOne = currentBasis;
    }
    return monomial;
}

template <std::size_t PolynomialDegree, typename FunctionType>
[[nodiscard]] consteval ChebyshevPolynomial<PolynomialDegree> buildChebyshevEstrinPolynomial(
    double lowerBound, double upperBound, FunctionType&& function) noexcept {
    const double midpoint = 0.5 * (lowerBound + upperBound);
    const double inverseHalfSpan = 2.0 / (upperBound - lowerBound);
    return ChebyshevPolynomial<PolynomialDegree>{
        .coefficients = convertChebyshevToMonomial<PolynomialDegree>(
            buildChebyshevCoefficientArray<PolynomialDegree>(lowerBound, upperBound, function)),
        .lowerBound = lowerBound,
        .upperBound = upperBound,
        .midpoint = midpoint,
        .inverseHalfSpan = inverseHalfSpan,
    };
}

template <std::size_t PanelCount, std::size_t PolynomialDegree, typename FunctionType>
[[nodiscard]] consteval PiecewiseChebyshevTable<PanelCount, PolynomialDegree> buildPiecewiseChebyshevClenshawTable(
    double lowerBound, double upperBound, FunctionType&& function) noexcept {
    PiecewiseChebyshevTable<PanelCount, PolynomialDegree> table{
        .panelCoefficients = {},
        .lowerBound = lowerBound,
        .upperBound = upperBound,
        .panelWidth = (upperBound - lowerBound) / static_cast<double>(PanelCount),
        .inversePanelWidth = static_cast<double>(PanelCount) / (upperBound - lowerBound),
    };
    for (std::size_t panelIndex = 0U; panelIndex < PanelCount; ++panelIndex) {
        const double panelLower = lowerBound + static_cast<double>(panelIndex) * table.panelWidth;
        const double panelUpper = (panelIndex + 1U == PanelCount) ? upperBound : (panelLower + table.panelWidth);
        table.panelCoefficients[panelIndex] =
            buildChebyshevCoefficientArray<PolynomialDegree>(panelLower, panelUpper, function);
    }
    return table;
}

template <std::size_t PanelCount, std::size_t PolynomialDegree, typename FunctionType>
[[nodiscard]] consteval PiecewiseChebyshevTable<PanelCount, PolynomialDegree> buildPiecewiseChebyshevEstrinTable(
    double lowerBound, double upperBound, FunctionType&& function) noexcept {
    auto table = buildPiecewiseChebyshevClenshawTable<PanelCount, PolynomialDegree>(lowerBound, upperBound, function);
    for (std::size_t panelIndex = 0U; panelIndex < PanelCount; ++panelIndex) {
        table.panelCoefficients[panelIndex] =
            convertChebyshevToMonomial<PolynomialDegree>(table.panelCoefficients[panelIndex]);
    }
    return table;
}

// Branchless FMA Clenshaw recurrence (Clenshaw 1955) for arbitrary-degree Chebyshev series on u in [-1, 1].
template <std::size_t PolynomialDegree>
[[nodiscard]] inline double evaluateChebyshevClenshawNormalized(
    const std::array<double, PolynomialDegree + 1U>& coefficients, double normalizedCoordinate) noexcept {
    const double twiceCoordinate = 2.0 * normalizedCoordinate;
    double recurrenceNext = 0.0;
    double recurrenceFollowing = 0.0;
    for (std::size_t degreeIndex = PolynomialDegree; degreeIndex >= 1U; --degreeIndex) {
        const double current =
            std::fma(twiceCoordinate, recurrenceNext, coefficients[degreeIndex] - recurrenceFollowing);
        recurrenceFollowing = recurrenceNext;
        recurrenceNext = current;
    }
    return std::fma(normalizedCoordinate, recurrenceNext, coefficients[0U] - recurrenceFollowing);
}

// Parallel Estrin tree evaluation of monomial-converted Chebyshev polynomials (log2(N+1) FMA latency levels).
template <std::size_t TermCount>
[[nodiscard]] inline double evaluateMonomialEstrinNormalized(const std::array<double, TermCount>& monomial,
                                                             double coordinate) noexcept {
    if constexpr (TermCount == 1U) {
        return monomial[0U];
    } else if constexpr (TermCount == 2U) {
        return std::fma(coordinate, monomial[1U], monomial[0U]);
    } else {
        constexpr std::size_t reducedCount = (TermCount + 1U) / 2U;
        std::array<double, reducedCount> paired{};
        for (std::size_t pairIndex = 0U; pairIndex < TermCount / 2U; ++pairIndex) {
            paired[pairIndex] = std::fma(coordinate, monomial[2U * pairIndex + 1U], monomial[2U * pairIndex]);
        }
        if constexpr ((TermCount & 1U) != 0U) {
            paired[reducedCount - 1U] = monomial[TermCount - 1U];
        }
        return evaluateMonomialEstrinNormalized<reducedCount>(paired, coordinate * coordinate);
    }
}

template <std::size_t PolynomialDegree>
[[nodiscard]] inline double evaluateChebyshevPolynomial(const ChebyshevPolynomial<PolynomialDegree>& polynomial,
                                                        double value) noexcept {
    const double normalizedCoordinate = (value - polynomial.midpoint) * polynomial.inverseHalfSpan;
    return evaluateMonomialEstrinNormalized<PolynomialDegree + 1U>(polynomial.coefficients, normalizedCoordinate);
}

struct UniformPanelLocation {
    std::size_t panelIndex = 0U;
    double normalizedCoordinate = 0.0;
};

[[nodiscard]] inline double clampToDomainNotANumberSafe(double value, double lowerBound, double upperBound) noexcept {
    return !(value >= lowerBound) ? lowerBound : (!(value <= upperBound) ? upperBound : value);
}

template <std::size_t PanelCount, std::size_t PolynomialDegree>
[[nodiscard]] inline UniformPanelLocation locateUniformChebyshevPanel(
    const PiecewiseChebyshevTable<PanelCount, PolynomialDegree>& table, double value) noexcept {
    const double clampedValue = clampToDomainNotANumberSafe(value, table.lowerBound, table.upperBound);
    const double scaledCoordinate = clampToDomainNotANumberSafe(
        (clampedValue - table.lowerBound) * table.inversePanelWidth, 0.0, static_cast<double>(PanelCount));
    const std::size_t panelIndex = std::min<std::size_t>(static_cast<std::size_t>(scaledCoordinate), PanelCount - 1U);
    return {panelIndex, std::fma(2.0, scaledCoordinate - static_cast<double>(panelIndex), -1.0)};
}

template <std::size_t PanelCount, std::size_t PolynomialDegree>
[[nodiscard]] inline double evaluatePiecewiseChebyshevTable(
    const PiecewiseChebyshevTable<PanelCount, PolynomialDegree>& table, double value) noexcept {
    const auto location = locateUniformChebyshevPanel(table, value);
    return evaluateMonomialEstrinNormalized<PolynomialDegree + 1U>(table.panelCoefficients[location.panelIndex],
                                                                   location.normalizedCoordinate);
}

// Portable Google Highway SIMD parallel Estrin evaluation over normalized coordinates u in [-1, 1].
template <std::size_t TermCount, typename HighwayTagType, typename HighwayVectorType>
[[nodiscard]] inline HighwayVectorType evaluateMonomialEstrinNormalizedHighway(
    HighwayTagType doubleTag, const std::array<double, TermCount>& monomial, HighwayVectorType coordinate) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    if constexpr (TermCount == 1U) {
        return highway::Set(doubleTag, monomial[0U]);
    } else if constexpr (TermCount == 2U) {
        return highway::MulAdd(coordinate, highway::Set(doubleTag, monomial[1U]),
                               highway::Set(doubleTag, monomial[0U]));
    } else {
        constexpr std::size_t lowerHalf = TermCount / 2U;
        std::array<HighwayVectorType, (TermCount + 1U) / 2U> paired{};
        for (std::size_t pairIndex = 0U; pairIndex < lowerHalf; ++pairIndex) {
            paired[pairIndex] = highway::MulAdd(coordinate, highway::Set(doubleTag, monomial[2U * pairIndex + 1U]),
                                                highway::Set(doubleTag, monomial[2U * pairIndex]));
        }
        if constexpr ((TermCount & 1U) != 0U) {
            paired[lowerHalf] = highway::Set(doubleTag, monomial[TermCount - 1U]);
        }
        auto power = highway::Mul(coordinate, coordinate);
        std::size_t activeCount = (TermCount + 1U) / 2U;
        while (activeCount > 1U) {
            const std::size_t nextPairs = activeCount / 2U;
            for (std::size_t pairIndex = 0U; pairIndex < nextPairs; ++pairIndex) {
                paired[pairIndex] = highway::MulAdd(power, paired[2U * pairIndex + 1U], paired[2U * pairIndex]);
            }
            if ((activeCount & 1U) != 0U) {
                paired[nextPairs] = paired[activeCount - 1U];
                activeCount = nextPairs + 1U;
            } else {
                activeCount = nextPairs;
            }
            power = highway::Mul(power, power);
        }
        return paired[0U];
    }
}

} // namespace derivean::simulation::thermodynamics
