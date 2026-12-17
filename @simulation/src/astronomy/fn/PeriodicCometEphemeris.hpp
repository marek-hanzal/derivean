#pragma once

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/AstronomyRandomHash.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/schema/PeriodicCometState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::astronomy {

inline constexpr double periodicCometEpochDurationSeconds = 1'000'000.0 * chronology::secondsPerJulianYear;
inline constexpr double periodicCometEpochOccurrenceProbability = 0.20;
inline constexpr std::uint64_t periodicCometHashDomainSalt = 0x434F4D45545F4550ULL;

// Evaluates a seed-driven rare Great Comet (~20% of 1 Myr geological epochs) with deterministic
// Keplerian orbital elements and perihelion aligned near each active epoch's Day-Time start so an
// apparition sweeps across the sky over several in-game weeks before receding to aphelion.
// Uses Whipple (1950) sublimation onset (< 3.2 AU) and projected anti-sunward Type I ion + curved
// Type II dust tail geometry in planet-fixed coordinates.
[[nodiscard]] inline PeriodicCometState evaluatePeriodicCometState(const DoubleDoubleValue& geologicalAgeSeconds,
                                                                   const math::Vector3Double& earthHeliocentricEcliptic,
                                                                   double sineObliquity, double cosineObliquity,
                                                                   double sineSpinPhase, double cosineSpinPhase,
                                                                   std::uint64_t astronomySeed = 0U,
                                                                   double precessionFromJ2000Radians = 0.0) noexcept {
    using namespace math;
    const AstronomyEpochLocation epoch = locateAstronomyEpoch(geologicalAgeSeconds, periodicCometEpochDurationSeconds);
    std::uint64_t hashState = mixAstronomySplitMix64(astronomySeed ^ (epoch.epochIndex * 0x9E3779B97F4A7C15ULL) ^
                                                     periodicCometHashDomainSalt);
    if (unitDoubleFromAstronomyHash(hashState) >= periodicCometEpochOccurrenceProbability) {
        return {
            .heliocentricDistanceAstronomicalUnits = 40.0,
            .geocentricDistanceAstronomicalUnits = 40.0,
            .activityIntensity = 0.0,
            .apparentTailLengthRadians = 0.0,
            .apparentComaRadiusRadians = 0.0,
        };
    }

    const auto nextUnitDouble = [&hashState]() noexcept {
        hashState = mixAstronomySplitMix64(hashState);
        return unitDoubleFromAstronomyHash(hashState);
    };
    const double perihelionDistanceAstronomicalUnits = 0.38 + 0.50 * nextUnitDouble();
    const double eccentricity = 0.94 + 0.052 * nextUnitDouble();
    const double inclinationDegrees = 20.0 + 135.0 * nextUnitDouble();
    const double ascendingNodeDegrees = 360.0 * nextUnitDouble();
    const double argumentOfPerihelionDegrees = 360.0 * nextUnitDouble();
    const double perihelionOffsetDays = -18.0 + 36.0 * nextUnitDouble();

    const double semimajorAxis = perihelionDistanceAstronomicalUnits / (1.0 - eccentricity);
    const double orbitalPeriodSeconds = semimajorAxis * std::sqrt(semimajorAxis) * chronology::secondsPerJulianYear;
    const DoubleDoubleValue perihelionOffsetSeconds =
        makeDoubleDouble(perihelionOffsetDays * chronology::secondsPerJulianDay);
    const DoubleDoubleValue revolutionsSincePerihelion =
        divideDoubleDouble(subtractDoubleDouble(epoch.localSecondsInEpoch, perihelionOffsetSeconds),
                           makeDoubleDouble(orbitalPeriodSeconds));
    const double meanAnomalyRadians =
        convertWrappedAngleToMinusPiPiDouble(wrapRevolutionsToMinusPiPiDoubleDouble(revolutionsSincePerihelion));
    const double eccentricAnomalyRadians = solveGeneralEccentricAnomaly(meanAnomalyRadians, eccentricity);

    const double cosineAnomaly = std::cos(eccentricAnomalyRadians);
    const double sineAnomaly = std::sin(eccentricAnomalyRadians);
    const double minorAxisFactor = std::sqrt(1.0 - eccentricity * eccentricity);
    const double heliocentricDistance = semimajorAxis * (1.0 - eccentricity * cosineAnomaly);
    const double inclinationRadians = inclinationDegrees * orbitalDegreesToRadians;
    const double ascendingNodeRadians = ascendingNodeDegrees * orbitalDegreesToRadians;
    const double argumentOfPerihelionRadians = argumentOfPerihelionDegrees * orbitalDegreesToRadians;

    const Vector3Double cometHeliocentric = projectOrbitalPlaneToEcliptic(
        semimajorAxis * (cosineAnomaly - eccentricity), semimajorAxis * minorAxisFactor * sineAnomaly,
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

    const double cosinePrecession = std::cos(precessionFromJ2000Radians);
    const double sinePrecession = std::sin(precessionFromJ2000Radians);
    const auto toPlanetFixed = [&](const Vector3Double& j2000EclipticVector) {
        const Vector3Double dateEcliptic{
            cosinePrecession * j2000EclipticVector.coordinateX - sinePrecession * j2000EclipticVector.coordinateY,
            sinePrecession * j2000EclipticVector.coordinateX + cosinePrecession * j2000EclipticVector.coordinateY,
            j2000EclipticVector.coordinateZ,
        };
        return normalizeVector(transformEclipticToPlanetFixed(dateEcliptic, sineObliquity, cosineObliquity,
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
