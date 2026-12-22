#pragma once

#include "kepler-orbit/fn/SolveEccentricAnomaly.hpp"
#include "math/constant/AngularConstants.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

// La2004 supplies heliocentric perihelion. The geocentric Sun is opposite Earth.
[[nodiscard]] inline double solarAnomaly(double solarLongitudeRadians, const SolarOrbitElements& orbit) noexcept {
    return std::remainder(solarLongitudeRadians - orbit.perihelionLongitudeRadians - std::numbers::pi,
                          math::fullRevolutionRadians);
}

// Invert the projected ellipse once to anchor the calendar to a true solstice.
[[nodiscard]] inline double meanSolarLongitude(double trueLongitudeRadians, const SolarOrbitElements& orbit) noexcept {
    const double trueAnomaly = solarAnomaly(trueLongitudeRadians, orbit);
    const double eccentricAnomaly =
        std::atan2(std::sqrt(1.0 - orbit.eccentricity * orbit.eccentricity) * std::sin(trueAnomaly),
                   orbit.eccentricity + std::cos(trueAnomaly));
    return trueLongitudeRadians +
           std::remainder(eccentricAnomaly - orbit.eccentricity * std::sin(eccentricAnomaly) - trueAnomaly,
                          math::fullRevolutionRadians);
}

// Return the bounded true-minus-mean longitude correction. Keep the unwrapped
// mean phase in split precision even after billions of revolutions.
[[nodiscard]] inline double solarEquationOfCenter(double meanLongitudeRadians, const SolarOrbitElements& orbit,
                                                  double& distanceInSemimajorAxes) noexcept {
    const double meanAnomaly = solarAnomaly(meanLongitudeRadians, orbit);
    const double eccentricAnomaly = solveEccentricAnomaly(meanAnomaly, orbit.eccentricity);
    const double cosine = std::cos(eccentricAnomaly);
    distanceInSemimajorAxes = 1.0 - orbit.eccentricity * cosine;
    const double trueAnomaly =
        std::atan2(std::sqrt(1.0 - orbit.eccentricity * orbit.eccentricity) * std::sin(eccentricAnomaly),
                   cosine - orbit.eccentricity);
    return std::remainder(trueAnomaly - meanAnomaly, math::fullRevolutionRadians);
}

} // namespace derivean::simulation::astronomy
