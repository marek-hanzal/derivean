#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

void evaluateCraterInteriorWallShape(double normalizedRadius, double complexityBlend, double peakRingBlend,
                                     double& wallHeightOut, double& wallDerivativeOut) noexcept {
    const double clampedRadius = std::clamp(normalizedRadius, 0.0, 1.0);
    const double simpleWall = clampedRadius * clampedRadius;
    const double simpleDerivative = 2.0 * clampedRadius;
    if (!(complexityBlend > 0.0)) {
        wallHeightOut = simpleWall;
        wallDerivativeOut = simpleDerivative;
        return;
    }

    constexpr double floorEndNormalizedRadius = 0.48;
    constexpr double wallSpanNormalizedRadius = 1.0 - floorEndNormalizedRadius;
    double complexWall = 0.0;
    double complexDerivative = 0.0;
    if (clampedRadius > floorEndNormalizedRadius) {
        const double rampCoordinate = (clampedRadius - floorEndNormalizedRadius) / wallSpanNormalizedRadius;
        const double terraceCycles = peakRingBlend > 0.5 ? 3.0 : 2.0;
        const double terraceAmplitude = 0.42 * complexityBlend;
        const double twoPiCycles = 2.0 * std::numbers::pi * terraceCycles;
        const double terracedCoordinate =
            rampCoordinate - (terraceAmplitude / twoPiCycles) * std::sin(twoPiCycles * rampCoordinate);
        const double terracedCoordinateDerivative = 1.0 - terraceAmplitude * std::cos(twoPiCycles * rampCoordinate);

        const double squared = terracedCoordinate * terracedCoordinate;
        const double cubed = squared * terracedCoordinate;
        complexWall = cubed * (2.5 - 1.5 * terracedCoordinate);
        const double baseDerivative = 1.5 * squared * (5.0 - 4.0 * terracedCoordinate);
        complexDerivative = baseDerivative * terracedCoordinateDerivative / wallSpanNormalizedRadius;
    }

    wallHeightOut = (1.0 - complexityBlend) * simpleWall + complexityBlend * complexWall;
    wallDerivativeOut = (1.0 - complexityBlend) * simpleDerivative + complexityBlend * complexDerivative;
}

void evaluateCentralUpliftShape(double normalizedRadius, double peakRingBlend, double& upliftHeightOut,
                                double* upliftDerivativeOut) noexcept {
    constexpr double upliftCutoffNormalizedRadius = 0.50;
    if (normalizedRadius >= upliftCutoffNormalizedRadius) {
        upliftHeightOut = 0.0;
        if (upliftDerivativeOut != nullptr) {
            *upliftDerivativeOut = 0.0;
        }
        return;
    }
    const double ringCenter = peakRingNormalizedRadius * peakRingBlend;
    const double gaussianSigma = 0.14 - 0.04 * peakRingBlend;
    const double inverseTwoSigmaSquared = 0.5 / (gaussianSigma * gaussianSigma);

    const double minusShift = normalizedRadius - ringCenter;
    const double plusShift = normalizedRadius + ringCenter;
    const double expMinus = std::exp(-minusShift * minusShift * inverseTwoSigmaSquared);
    const double expPlus = std::exp(-plusShift * plusShift * inverseTwoSigmaSquared);

    const double normalization = 1.0 + std::exp(-(2.0 * ringCenter) * (2.0 * ringCenter) * inverseTwoSigmaSquared);
    const double rawSymmetric = (expMinus + expPlus) / normalization;

    if (upliftDerivativeOut != nullptr) {
        const double rawDerivative =
            (-2.0 * inverseTwoSigmaSquared * (minusShift * expMinus + plusShift * expPlus)) / normalization;
        double taperDerivative = 0.0;
        const double taper = evaluateQuinticTaper(normalizedRadius / upliftCutoffNormalizedRadius, &taperDerivative);
        const double taperDerivativeByRadius = taperDerivative / upliftCutoffNormalizedRadius;
        upliftHeightOut = rawSymmetric * taper;
        *upliftDerivativeOut = rawDerivative * taper + rawSymmetric * taperDerivativeByRadius;
        return;
    }
    const double taper = evaluateQuinticTaper(normalizedRadius * (1.0 / upliftCutoffNormalizedRadius));
    upliftHeightOut = rawSymmetric * taper;
}

void evaluateCentralUpliftShape(double normalizedRadius, double peakRingBlend, double& upliftHeightOut,
                                double& upliftDerivativeOut) noexcept {
    evaluateCentralUpliftShape(normalizedRadius, peakRingBlend, upliftHeightOut, &upliftDerivativeOut);
}

void evaluateExteriorEjectaShape(double normalizedRadius, double outerRadiusMultiple, double& ejectaHeightOut,
                                 double& ejectaDerivativeOut) noexcept {
    if (normalizedRadius >= outerRadiusMultiple) {
        ejectaHeightOut = 0.0;
        ejectaDerivativeOut = 0.0;
        return;
    }
    const double clampedRadius = std::max(normalizedRadius, 1.0);
    const double inverseRadius = 1.0 / clampedRadius;
    const double inverseCubed = inverseRadius * inverseRadius * inverseRadius;
    const double ejectaSpan = std::max(outerRadiusMultiple - 1.0, 1.0e-6);
    double taperDerivative = 0.0;
    const double taper = evaluateQuinticTaper((clampedRadius - 1.0) / ejectaSpan, &taperDerivative);
    ejectaHeightOut = inverseCubed * taper;
    ejectaDerivativeOut = (-3.0 * inverseCubed * inverseRadius) * taper + inverseCubed * (taperDerivative / ejectaSpan);
}

void evaluateFreshCraterRawProfile(double normalizedRadius, double excavationDepthMeters, double rimHeightMeters,
                                   double centralUpliftHeightMeters, double complexityBlend, double peakRingBlend,
                                   double outerRadiusMultiple, double& heightMetersOut,
                                   double& derivativeByNormalizedRadiusOut) noexcept {
    if (normalizedRadius >= outerRadiusMultiple) {
        heightMetersOut = 0.0;
        derivativeByNormalizedRadiusOut = 0.0;
        return;
    }

    const auto evaluateInterior = [&](double radiusRatio, double& heightOut, double& derivativeOut) noexcept {
        double wallShape = 0.0;
        double wallDerivative = 0.0;
        evaluateCraterInteriorWallShape(radiusRatio, complexityBlend, peakRingBlend, wallShape, wallDerivative);
        double upliftShape = 0.0;
        double upliftDerivative = 0.0;
        if (centralUpliftHeightMeters > 0.0) {
            evaluateCentralUpliftShape(radiusRatio, peakRingBlend, upliftShape, &upliftDerivative);
        }
        const double totalRelief = excavationDepthMeters + rimHeightMeters;
        heightOut = -excavationDepthMeters + totalRelief * wallShape + centralUpliftHeightMeters * upliftShape;
        derivativeOut = totalRelief * wallDerivative + centralUpliftHeightMeters * upliftDerivative;
    };

    const auto evaluateExterior = [&](double radiusRatio, double& heightOut, double& derivativeOut) noexcept {
        double ejectaShape = 0.0;
        double ejectaDerivative = 0.0;
        evaluateExteriorEjectaShape(radiusRatio, outerRadiusMultiple, ejectaShape, ejectaDerivative);
        heightOut = rimHeightMeters * ejectaShape;
        derivativeOut = rimHeightMeters * ejectaDerivative;
    };

    constexpr double rimRoundingHalfWidth = 0.04;
    constexpr double leftEndpoint = 1.0 - rimRoundingHalfWidth;
    constexpr double rightEndpoint = 1.0 + rimRoundingHalfWidth;
    if (normalizedRadius <= leftEndpoint) {
        evaluateInterior(normalizedRadius, heightMetersOut, derivativeByNormalizedRadiusOut);
        return;
    }
    if (normalizedRadius >= rightEndpoint) {
        evaluateExterior(normalizedRadius, heightMetersOut, derivativeByNormalizedRadiusOut);
        return;
    }

    double leftHeight = 0.0;
    double leftSlope = 0.0;
    double rightHeight = 0.0;
    double rightSlope = 0.0;
    evaluateInterior(leftEndpoint, leftHeight, leftSlope);
    evaluateExterior(rightEndpoint, rightHeight, rightSlope);

    constexpr double bridgeWidth = 2.0 * rimRoundingHalfWidth;
    const double parameter = (normalizedRadius - leftEndpoint) / bridgeWidth;
    const double squared = parameter * parameter;
    const double cubed = squared * parameter;
    const double basisH00 = 2.0 * cubed - 3.0 * squared + 1.0;
    const double basisH10 = cubed - 2.0 * squared + parameter;
    const double basisH01 = -2.0 * cubed + 3.0 * squared;
    const double basisH11 = cubed - squared;

    const double derivativeH00 = 6.0 * squared - 6.0 * parameter;
    const double derivativeH10 = 3.0 * squared - 4.0 * parameter + 1.0;
    const double derivativeH01 = -6.0 * squared + 6.0 * parameter;
    const double derivativeH11 = 3.0 * squared - 2.0 * parameter;

    heightMetersOut = basisH00 * leftHeight + basisH10 * (bridgeWidth * leftSlope) + basisH01 * rightHeight +
                      basisH11 * (bridgeWidth * rightSlope);
    derivativeByNormalizedRadiusOut = (derivativeH00 * leftHeight + derivativeH10 * (bridgeWidth * leftSlope) +
                                       derivativeH01 * rightHeight + derivativeH11 * (bridgeWidth * rightSlope)) /
                                      bridgeWidth;
}

double evaluateFreshCraterRawHeightOnly(double normalizedRadius, double excavationDepthMeters, double rimHeightMeters,
                                        double centralUpliftHeightMeters, double complexityBlend, double peakRingBlend,
                                        double outerRadiusMultiple, double inverseEjectaSpan) noexcept {
    if (normalizedRadius >= outerRadiusMultiple) {
        return 0.0;
    }

    constexpr double rimRoundingHalfWidth = 0.04;
    constexpr double leftEndpoint = 1.0 - rimRoundingHalfWidth;
    constexpr double rightEndpoint = 1.0 + rimRoundingHalfWidth;
    if (normalizedRadius >= rightEndpoint) {
        const double inverseRadius = 1.0 / normalizedRadius;
        const double inverseCubed = inverseRadius * inverseRadius * inverseRadius;
        const double taper = evaluateQuinticTaper((normalizedRadius - 1.0) * inverseEjectaSpan);
        return rimHeightMeters * inverseCubed * taper;
    }

    if (normalizedRadius <= leftEndpoint) {
        const double clampedRadius = std::clamp(normalizedRadius, 0.0, 1.0);
        const double simpleWall = clampedRadius * clampedRadius;
        double wallShape = simpleWall;
        if (complexityBlend > 0.0) {
            constexpr double floorEndNormalizedRadius = 0.48;
            constexpr double inverseWallSpan = 1.0 / (1.0 - floorEndNormalizedRadius);
            double complexWall = 0.0;
            if (clampedRadius > floorEndNormalizedRadius) {
                const double rampCoordinate = (clampedRadius - floorEndNormalizedRadius) * inverseWallSpan;
                const double terraceCycles = peakRingBlend > 0.5 ? 3.0 : 2.0;
                const double terraceAmplitude = 0.42 * complexityBlend;
                const double twoPiCycles = 2.0 * std::numbers::pi * terraceCycles;
                const double terracedCoordinate =
                    rampCoordinate - (terraceAmplitude / twoPiCycles) * std::sin(twoPiCycles * rampCoordinate);
                const double squared = terracedCoordinate * terracedCoordinate;
                complexWall = squared * terracedCoordinate * (2.5 - 1.5 * terracedCoordinate);
            }
            wallShape = (1.0 - complexityBlend) * simpleWall + complexityBlend * complexWall;
        }
        double upliftHeight = 0.0;
        if (centralUpliftHeightMeters > 0.0 && normalizedRadius < 0.50) {
            double upliftShape = 0.0;
            evaluateCentralUpliftShape(normalizedRadius, peakRingBlend, upliftShape);
            upliftHeight = centralUpliftHeightMeters * upliftShape;
        }
        return -excavationDepthMeters + (excavationDepthMeters + rimHeightMeters) * wallShape + upliftHeight;
    }

    // Rim-crest Hermite bridge [0.96, 1.04]: reuse exact boundary height & slope evaluation.
    double heightMeters = 0.0;
    double unusedDerivative = 0.0;
    evaluateFreshCraterRawProfile(normalizedRadius, excavationDepthMeters, rimHeightMeters, centralUpliftHeightMeters,
                                  complexityBlend, peakRingBlend, outerRadiusMultiple, heightMeters, unusedDerivative);
    return heightMeters;
}

} // namespace derivean::simulation::crustalImpacts
