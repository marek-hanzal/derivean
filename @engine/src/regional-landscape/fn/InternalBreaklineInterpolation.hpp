#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::engine::regionalLandscape::detail {

struct BreaklineTriangulatedValue {
    double value = 0.0;
    double derivativeU = 0.0;
    double derivativeV = 0.0;
};

// Evaluates piecewise-linear contour-aligned triangle reconstruction across a 2x2 quad: splitting along the diagonal
// with the smaller height contrast aligns triangle edges strictly along cliff rims & shear scarps, guaranteeing zero
// Gibbs ringing (value strictly within [min, max] of the 4 corners) and crisp un-blurred breaklines.
[[nodiscard]] inline BreaklineTriangulatedValue evaluateContourAlignedQuadElevation(
    double elevationZeroZero, double elevationOneZero, double elevationZeroOne, double elevationOneOne,
    double fractionU, double fractionV) noexcept {
    const auto evaluateMainDiagonal = [&]() noexcept -> BreaklineTriangulatedValue {
        if (fractionU >= fractionV) {
            return {
                elevationZeroZero + fractionU * (elevationOneZero - elevationZeroZero) +
                    fractionV * (elevationOneOne - elevationOneZero),
                elevationOneZero - elevationZeroZero,
                elevationOneOne - elevationOneZero,
            };
        }
        return {
            elevationZeroZero + fractionU * (elevationOneOne - elevationZeroOne) +
                fractionV * (elevationZeroOne - elevationZeroZero),
            elevationOneOne - elevationZeroOne,
            elevationZeroOne - elevationZeroZero,
        };
    };
    const auto evaluateAntiDiagonal = [&]() noexcept -> BreaklineTriangulatedValue {
        if (fractionU + fractionV <= 1.0) {
            return {
                elevationZeroZero + fractionU * (elevationOneZero - elevationZeroZero) +
                    fractionV * (elevationZeroOne - elevationZeroZero),
                elevationOneZero - elevationZeroZero,
                elevationZeroOne - elevationZeroZero,
            };
        }
        return {
            elevationOneOne + (1.0 - fractionU) * (elevationZeroOne - elevationOneOne) +
                (1.0 - fractionV) * (elevationOneZero - elevationOneOne),
            elevationOneOne - elevationZeroOne,
            elevationOneOne - elevationOneZero,
        };
    };

    const double mainDifference = std::abs(elevationZeroZero - elevationOneOne);
    const double antiDifference = std::abs(elevationOneZero - elevationZeroOne);
    const double cellRange = std::max({elevationZeroZero, elevationOneZero, elevationZeroOne, elevationOneOne}) -
                             std::min({elevationZeroZero, elevationOneZero, elevationZeroOne, elevationOneOne});
    const double transitionBand = 0.05 * std::max(cellRange, 1.0e-4);
    const double differenceDelta = antiDifference - mainDifference;

    if (differenceDelta >= transitionBand) {
        return evaluateMainDiagonal();
    }
    if (differenceDelta <= -transitionBand) {
        return evaluateAntiDiagonal();
    }
    const double mainWeight = 0.5 + 0.5 * (differenceDelta / transitionBand);
    const BreaklineTriangulatedValue mainSample = evaluateMainDiagonal();
    const BreaklineTriangulatedValue antiSample = evaluateAntiDiagonal();
    return {
        antiSample.value + mainWeight * (mainSample.value - antiSample.value),
        antiSample.derivativeU + mainWeight * (mainSample.derivativeU - antiSample.derivativeU),
        antiSample.derivativeV + mainWeight * (mainSample.derivativeV - antiSample.derivativeV),
    };
}

} // namespace derivean::engine::regionalLandscape::detail
