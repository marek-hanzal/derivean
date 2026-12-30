#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::columnThermal::detail {

struct SmoothMeltMobilityKnot {
    double value = 0.0;
    double firstCoefficient = 0.0;
    double secondCoefficient = 0.0;
    double thirdCoefficient = 0.0;
    double fourthCoefficient = 0.0;
    double fifthCoefficient = 0.0;
};

inline constexpr std::size_t fastMobilityTableSegments = 512U;
inline constexpr double fastErrorFunctionDomainLimit = 6.0;
inline constexpr double fastMobilityUpperDomain =
    planetColumns::crustMeltPercolationThreshold + fastErrorFunctionDomainLimit * meltMobilityTransitionWidth;
inline constexpr double fastMobilityStep = fastMobilityUpperDomain / static_cast<double>(fastMobilityTableSegments);
inline constexpr double fastMobilityInverseStep =
    static_cast<double>(fastMobilityTableSegments) / fastMobilityUpperDomain;

[[nodiscard]] inline const std::array<SmoothMeltMobilityKnot, fastMobilityTableSegments + 1U>&
acquireFastSmoothMeltMobilityTable() noexcept {
    static const std::array<SmoothMeltMobilityKnot, fastMobilityTableSegments + 1U> table = []() noexcept {
        std::array<SmoothMeltMobilityKnot, fastMobilityTableSegments + 1U> knots{};
        constexpr double percolationThreshold = planetColumns::crustMeltPercolationThreshold;
        constexpr double inverseWidth = 1.0 / meltMobilityTransitionWidth;
        const double inverseSquareRootPi = std::numbers::inv_sqrtpi;
        for (std::size_t index = 0U; index <= fastMobilityTableSegments; ++index) {
            const double liquidFraction = static_cast<double>(index) * fastMobilityStep;
            const double coordinate = (liquidFraction - percolationThreshold) * inverseWidth;
            const double coordinateSquared = coordinate * coordinate;
            const double firstDerivativeCoordinate = inverseSquareRootPi * std::exp(-coordinateSquared);
            const double firstScale = inverseWidth;
            const double secondScale = firstScale * inverseWidth;
            const double thirdScale = secondScale * inverseWidth;
            const double fourthScale = thirdScale * inverseWidth;
            const double fifthScale = fourthScale * inverseWidth;
            knots[index] = SmoothMeltMobilityKnot{
                .value = 0.5 * (1.0 + std::erf(coordinate)),
                .firstCoefficient = firstDerivativeCoordinate * firstScale,
                .secondCoefficient = firstDerivativeCoordinate * (-coordinate) * secondScale,
                .thirdCoefficient =
                    firstDerivativeCoordinate * ((2.0 * coordinateSquared - 1.0) * (1.0 / 3.0)) * thirdScale,
                .fourthCoefficient = firstDerivativeCoordinate *
                                     (coordinate * (3.0 - 2.0 * coordinateSquared) * (1.0 / 6.0)) * fourthScale,
                .fifthCoefficient =
                    firstDerivativeCoordinate *
                    ((4.0 * coordinateSquared * coordinateSquared - 12.0 * coordinateSquared + 3.0) * (1.0 / 30.0)) *
                    fifthScale,
            };
        }
        return knots;
    }();
    return table;
}

// Evaluates 0.5 * (1 + erf((liquidFraction - 0.40) / 0.08)) in 5 FMAs via a direct precomputed 512-knot degree-5
// Taylor table on [0, 0.88] (|delta_z| <= 0.01074 -> max error < 2e-14 across the entire real line).
[[nodiscard]] inline double evaluateFastColumnSmoothMeltMobility(double liquidFraction) noexcept {
    if (liquidFraction <= 0.0) {
        if (liquidFraction == 0.0) {
            return acquireFastSmoothMeltMobilityTable()[0U].value;
        }
        const double argument =
            (liquidFraction - planetColumns::crustMeltPercolationThreshold) / meltMobilityTransitionWidth;
        return argument <= -fastErrorFunctionDomainLimit ? 0.0 : 0.5 * (1.0 + std::erf(argument));
    }
    if (liquidFraction >= fastMobilityUpperDomain) {
        return 1.0;
    }
    const std::size_t knotIndex = static_cast<std::size_t>(liquidFraction * fastMobilityInverseStep + 0.5);
    const double delta = liquidFraction - static_cast<double>(knotIndex) * fastMobilityStep;
    const SmoothMeltMobilityKnot& knot = acquireFastSmoothMeltMobilityTable()[knotIndex];
    double polynomial = std::fma(knot.fifthCoefficient, delta, knot.fourthCoefficient);
    polynomial = std::fma(polynomial, delta, knot.thirdCoefficient);
    polynomial = std::fma(polynomial, delta, knot.secondCoefficient);
    polynomial = std::fma(polynomial, delta, knot.firstCoefficient);
    return std::fma(polynomial, delta, knot.value);
}

// Evaluates exp(exponent) to < 1 ULP on [-3.5, 0.0] via a 256-knot L1-resident table + degree-5 Taylor expansion
// (|delta| <= 0.00684 -> remainder <= 1.4e-16). Used for VFT liquid silicate magma-ocean viscosity prefactors.
[[nodiscard]] inline double evaluateFastNegativeExponential(double exponent) noexcept {
    constexpr std::size_t segments = 256U;
    constexpr double domainMagnitude = 3.5;
    constexpr double step = domainMagnitude / static_cast<double>(segments);
    constexpr double inverseStep = static_cast<double>(segments) / domainMagnitude;
    if (exponent < -domainMagnitude || exponent > 0.0) {
        return std::exp(exponent);
    }
    static const std::array<double, segments + 1U> table = []() noexcept {
        std::array<double, segments + 1U> values{};
        for (std::size_t index = 0U; index <= segments; ++index) {
            values[index] = std::exp(-static_cast<double>(index) * step);
        }
        return values;
    }();
    const double negated = -exponent;
    const std::size_t knotIndex = static_cast<std::size_t>(negated * inverseStep + 0.5);
    const double delta = exponent + static_cast<double>(knotIndex) * step;
    double factor = std::fma(1.0 / 120.0, delta, 1.0 / 24.0);
    factor = std::fma(factor, delta, 1.0 / 6.0);
    factor = std::fma(factor, delta, 0.5);
    factor = std::fma(factor, delta, 1.0);
    return table[knotIndex] * std::fma(factor, delta, 1.0);
}

} // namespace derivean::simulation::columnThermal::detail
