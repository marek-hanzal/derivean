#pragma once

#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "kepler-orbit/fn/SolveEccentricAnomaly.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

inline constexpr double orbitalDegreesToRadians = std::numbers::pi / 180.0;

// Solves Kepler's equation M = E - e * sin(E) to < 1e-13 rad across all elliptic eccentricities [0, 0.999999].
[[nodiscard]] inline double solveGeneralEccentricAnomaly(double meanAnomalyRadians, double eccentricity) noexcept {
    return solveEccentricAnomaly(meanAnomalyRadians, eccentricity);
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
