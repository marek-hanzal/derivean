#pragma once

#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

inline constexpr double orbitalDegreesToRadians = std::numbers::pi / 180.0;

// Solves Kepler's equation M = E - e * sin(E) to < 1e-13 rad across all elliptic eccentricities [0, 0.9999].
[[nodiscard]] inline double solveGeneralEccentricAnomaly(double meanAnomalyRadians, double eccentricity) noexcept {
    const double wrappedMeanAnomaly = std::remainder(meanAnomalyRadians, orbitalRevolutionRadians);
    const double safeEccentricity = std::clamp(eccentricity, 0.0, 0.9999);
    if (safeEccentricity == 0.0 || wrappedMeanAnomaly == 0.0) {
        return wrappedMeanAnomaly;
    }

    double eccentricAnomaly =
        safeEccentricity < 0.8
            ? (wrappedMeanAnomaly + safeEccentricity * std::sin(wrappedMeanAnomaly))
            : std::clamp(wrappedMeanAnomaly + std::copysign(0.85 * safeEccentricity, wrappedMeanAnomaly),
                         -std::numbers::pi, std::numbers::pi);
    for (int iterationIndex = 0; iterationIndex < 16; ++iterationIndex) {
        const double sineAnomaly = std::sin(eccentricAnomaly);
        const double cosineAnomaly = std::cos(eccentricAnomaly);
        const double residual = eccentricAnomaly - safeEccentricity * sineAnomaly - wrappedMeanAnomaly;
        if (std::abs(residual) <= 1.0e-13) {
            return eccentricAnomaly;
        }
        const double firstDerivative = 1.0 - safeEccentricity * cosineAnomaly;
        const double secondDerivative = safeEccentricity * sineAnomaly;
        const double halleyDenominator = firstDerivative - 0.5 * residual * secondDerivative / firstDerivative;
        const double step =
            std::abs(halleyDenominator) > 1.0e-12 ? (residual / halleyDenominator) : (residual / firstDerivative);
        eccentricAnomaly = std::clamp(eccentricAnomaly - step, -std::numbers::pi, std::numbers::pi);
    }

    double lowerBound = -std::numbers::pi;
    double upperBound = std::numbers::pi;
    for (int bisectionIndex = 0; bisectionIndex < 64; ++bisectionIndex) {
        const double midpoint = 0.5 * (lowerBound + upperBound);
        const double residual = midpoint - safeEccentricity * std::sin(midpoint) - wrappedMeanAnomaly;
        if (residual < 0.0) {
            lowerBound = midpoint;
        } else {
            upperBound = midpoint;
        }
    }
    return 0.5 * (lowerBound + upperBound);
}

// Rotates a J2000 ecliptic vector into DeRivean's Y-up planet-fixed coordinate frame.
[[nodiscard]] inline math::Vector3Double transformEclipticToPlanetFixed(const math::Vector3Double& eclipticVector,
                                                                        double sineObliquity, double cosineObliquity,
                                                                        double sineSpinPhase,
                                                                        double cosineSpinPhase) noexcept {
    const double equatorialEast =
        cosineObliquity * eclipticVector.coordinateY - sineObliquity * eclipticVector.coordinateZ;
    return {
        cosineSpinPhase * eclipticVector.coordinateX + sineSpinPhase * equatorialEast,
        sineObliquity * eclipticVector.coordinateY + cosineObliquity * eclipticVector.coordinateZ,
        sineSpinPhase * eclipticVector.coordinateX - cosineSpinPhase * equatorialEast,
    };
}

// Projects orbital-plane (perihelion, perpendicular) coordinates into J2000 heliocentric ecliptic axes.
[[nodiscard]] inline math::Vector3Double projectOrbitalPlaneToEcliptic(double alongPerihelion,
                                                                       double perpendicularPerihelion,
                                                                       double inclinationRadians,
                                                                       double ascendingNodeRadians,
                                                                       double argumentOfPerihelionRadians) noexcept {
    using namespace math;
    const double sineNode = std::sin(ascendingNodeRadians);
    const double cosineNode = std::cos(ascendingNodeRadians);
    const double sineInclination = std::sin(inclinationRadians);
    const double cosineInclination = std::cos(inclinationRadians);
    const Vector3Double alongNode{cosineNode, sineNode, 0.0};
    const Vector3Double acrossNode{-sineNode * cosineInclination, cosineNode * cosineInclination, sineInclination};
    const double sineArgument = std::sin(argumentOfPerihelionRadians);
    const double cosineArgument = std::cos(argumentOfPerihelionRadians);
    const double nodeCoordinate = alongPerihelion * cosineArgument - perpendicularPerihelion * sineArgument;
    const double acrossNodeCoordinate = alongPerihelion * sineArgument + perpendicularPerihelion * cosineArgument;
    return addVectors(scaleVector(alongNode, nodeCoordinate), scaleVector(acrossNode, acrossNodeCoordinate));
}

} // namespace derivean::simulation::astronomy
