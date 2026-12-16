#pragma once

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/schema/PeriodicCometState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

// Evaluates the deterministic Halley-class periodic Great Comet orbit, Whipple sublimation
// activity envelope (proportional to r^-3.5 inside 3.2 AU, zero beyond), and projected
// anti-sunward Type I ion tail + trailing Type II dust tail axes in planet-fixed coordinates.
[[nodiscard]] inline PeriodicCometState evaluatePeriodicCometState(const DoubleDoubleValue& geologicalAgeSeconds,
                                                                   const math::Vector3Double& earthHeliocentricEcliptic,
                                                                   double sineObliquity, double cosineObliquity,
                                                                   double sineSpinPhase,
                                                                   double cosineSpinPhase) noexcept {
    using namespace math;
    const double semimajorAxis = periodicCometPerihelionDistanceAstronomicalUnits / (1.0 - periodicCometEccentricity);
    const double orbitalPeriodSeconds = semimajorAxis * std::sqrt(semimajorAxis) * chronology::secondsPerJulianYear;
    const DoubleDoubleValue perihelionReferenceSeconds = subtractDoubleDouble(
        makeDoubleDouble(chronology::planetGenerationEnd.epochSeconds),
        makeDoubleDouble(periodicCometPerihelionLeadBeforeGenerationEndDays * chronology::secondsPerJulianDay));
    const DoubleDoubleValue revolutionsSincePerihelion = divideDoubleDouble(
        subtractDoubleDouble(geologicalAgeSeconds, perihelionReferenceSeconds), makeDoubleDouble(orbitalPeriodSeconds));
    const double meanAnomalyRadians =
        convertWrappedAngleToMinusPiPiDouble(wrapRevolutionsToMinusPiPiDoubleDouble(revolutionsSincePerihelion));
    const double eccentricAnomalyRadians = solveGeneralEccentricAnomaly(meanAnomalyRadians, periodicCometEccentricity);

    const double cosineAnomaly = std::cos(eccentricAnomalyRadians);
    const double sineAnomaly = std::sin(eccentricAnomalyRadians);
    const double minorAxisFactor = std::sqrt(1.0 - periodicCometEccentricity * periodicCometEccentricity);
    const double heliocentricDistance = semimajorAxis * (1.0 - periodicCometEccentricity * cosineAnomaly);
    const double inclinationRadians = periodicCometInclinationDegrees * orbitalDegreesToRadians;
    const double ascendingNodeRadians = periodicCometAscendingNodeDegrees * orbitalDegreesToRadians;
    const double argumentOfPerihelionRadians = periodicCometArgumentOfPerihelionDegrees * orbitalDegreesToRadians;

    const Vector3Double cometHeliocentric = projectOrbitalPlaneToEcliptic(
        semimajorAxis * (cosineAnomaly - periodicCometEccentricity), semimajorAxis * minorAxisFactor * sineAnomaly,
        inclinationRadians, ascendingNodeRadians, argumentOfPerihelionRadians);
    const Vector3Double cometVelocityDirection =
        normalizeVector(projectOrbitalPlaneToEcliptic(-sineAnomaly, minorAxisFactor * cosineAnomaly, inclinationRadians,
                                                      ascendingNodeRadians, argumentOfPerihelionRadians));

    const Vector3Double geocentricEcliptic = subtractVectors(cometHeliocentric, earthHeliocentricEcliptic);
    const double geocentricDistance = std::max(computeVectorLength(geocentricEcliptic), 1.0e-5);
    const Vector3Double geocentricUnitEcliptic = scaleVector(geocentricEcliptic, 1.0 / geocentricDistance);
    const Vector3Double antiSunwardThreeDimensional = normalizeVector(cometHeliocentric);
    const Vector3Double antiSunwardProjected = subtractVectors(
        antiSunwardThreeDimensional,
        scaleVector(geocentricUnitEcliptic, computeDotProduct(antiSunwardThreeDimensional, geocentricUnitEcliptic)));
    const double projectedForeshortening = computeVectorLength(antiSunwardProjected);
    const Vector3Double ionTailAxisEcliptic =
        projectedForeshortening > 1.0e-5
            ? scaleVector(antiSunwardProjected, 1.0 / projectedForeshortening)
            : normalizeVector(
                  subtractVectors(cometVelocityDirection,
                                  scaleVector(geocentricUnitEcliptic,
                                              computeDotProduct(cometVelocityDirection, geocentricUnitEcliptic))));
    const Vector3Double dustDirectionThreeDimensional = normalizeVector(
        addVectors(scaleVector(antiSunwardThreeDimensional, 0.72), scaleVector(cometVelocityDirection, -0.69)));
    const Vector3Double dustProjected = subtractVectors(
        dustDirectionThreeDimensional,
        scaleVector(geocentricUnitEcliptic, computeDotProduct(dustDirectionThreeDimensional, geocentricUnitEcliptic)));
    const Vector3Double dustTailAxisEcliptic =
        computeVectorLength(dustProjected) > 1.0e-5 ? normalizeVector(dustProjected) : ionTailAxisEcliptic;

    double activityIntensity = 0.0;
    double apparentTailLengthRadians = 0.0;
    double apparentComaRadiusRadians = 0.0;
    if (heliocentricDistance < periodicCometSublimationCutoffAstronomicalUnits) {
        const double windowProgress =
            std::clamp((periodicCometSublimationCutoffAstronomicalUnits - heliocentricDistance) / 1.0, 0.0, 1.0);
        const double sublimationWindow = windowProgress * windowProgress * (3.0 - 2.0 * windowProgress);
        const double rawActivity =
            sublimationWindow * std::pow(heliocentricDistance, -3.5) * std::pow(geocentricDistance, -1.5);
        activityIntensity = std::min(rawActivity, 3.5);
        const double physicalTailLengthAstronomicalUnits =
            0.18 * sublimationWindow * std::pow(std::max(heliocentricDistance, 0.35), -1.15);
        apparentTailLengthRadians =
            std::clamp(std::atan2(physicalTailLengthAstronomicalUnits * std::max(projectedForeshortening, 0.18),
                                  geocentricDistance),
                       0.0, 0.21);
        apparentComaRadiusRadians =
            std::clamp(0.0022 * std::pow(std::max(geocentricDistance, 0.25), -0.85) * (0.4 + 0.6 * sublimationWindow),
                       0.0008, 0.0090);
    }

    const auto toPlanetFixed = [&](const Vector3Double& eclipticVector) {
        return normalizeVector(transformEclipticToPlanetFixed(eclipticVector, sineObliquity, cosineObliquity,
                                                              sineSpinPhase, cosineSpinPhase));
    };
    return {
        .geocentricDirectionUnit = toPlanetFixed(geocentricUnitEcliptic),
        .antiSunwardTailAxisUnit = toPlanetFixed(ionTailAxisEcliptic),
        .dustTailAxisUnit = toPlanetFixed(dustTailAxisEcliptic),
        .heliocentricDistanceAstronomicalUnits = heliocentricDistance,
        .geocentricDistanceAstronomicalUnits = geocentricDistance,
        .activityIntensity = activityIntensity,
        .apparentTailLengthRadians = apparentTailLengthRadians,
        .apparentComaRadiusRadians = apparentComaRadiusRadians,
    };
}

} // namespace derivean::simulation::astronomy
