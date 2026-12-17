#include "astronomy/fn/SolarSystemEphemeris.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/GalacticSupernovaEphemeris.hpp"
#include "astronomy/fn/HadeanZodiacalDust.hpp"
#include "astronomy/fn/NiceModelMigrationEphemeris.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/fn/PeriodicCometEphemeris.hpp"
#include "astronomy/fn/SolarSystemPhotometry.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {
namespace {

[[nodiscard]] double evaluateWrappedAngleFromRate(double referenceAngleDegrees, double rateDegreesPerCentury,
                                                  const DoubleDoubleValue& secondsFromJ2000) noexcept {
    const DoubleDoubleValue revolutions =
        divideDoubleDouble(multiplyDoubleDouble(secondsFromJ2000, makeDoubleDouble(rateDegreesPerCentury / 360.0)),
                           makeDoubleDouble(secondsPerJulianCentury));
    const DoubleDoubleValue totalRadians =
        addDoubleDouble(makeDoubleDouble(referenceAngleDegrees * orbitalDegreesToRadians),
                        wrapRevolutionsToMinusPiPiDoubleDouble(revolutions));
    return convertWrappedAngleToMinusPiPiDouble(wrapAngleToMinusPiPiDoubleDouble(totalRadians));
}

[[nodiscard]] double evaluateContinuousMeanLongitudeRadians(const SolarSystemPlanetElements& elements,
                                                            const DoubleDoubleValue& geologicalAgeSeconds,
                                                            const DoubleDoubleValue& referenceJ2000Seconds) noexcept {
    const double modernRateRadiansPerSecond =
        (elements.meanLongitudeRateDegreesPerCentury * orbitalDegreesToRadians) / secondsPerJulianCentury;
    const DoubleDoubleValue secondsFromJ2000 = subtractDoubleDouble(geologicalAgeSeconds, referenceJ2000Seconds);
    const DoubleDoubleValue migrationEndSeconds = makeDoubleDouble(niceModelMigrationEndSeconds);
    const bool migratesInEarlyEpoch = std::abs(elements.earlyNiceModelSemimajorAxisAstronomicalUnits -
                                               elements.semimajorAxisAstronomicalUnits) > 1.0e-9;
    if (!migratesInEarlyEpoch || compareDoubleDouble(geologicalAgeSeconds, migrationEndSeconds) >= 0) {
        return evaluateWrappedAngleFromRate(elements.meanLongitudeDegrees, elements.meanLongitudeRateDegreesPerCentury,
                                            secondsFromJ2000);
    }

    const DoubleDoubleValue migrationEndFromJ2000 = subtractDoubleDouble(migrationEndSeconds, referenceJ2000Seconds);
    const DoubleDoubleValue phaseAtMigrationEndRadians =
        addDoubleDouble(makeDoubleDouble(elements.meanLongitudeDegrees * orbitalDegreesToRadians),
                        wrapRevolutionsToMinusPiPiDoubleDouble(divideDoubleDouble(
                            multiplyDoubleDouble(migrationEndFromJ2000,
                                                 makeDoubleDouble(elements.meanLongitudeRateDegreesPerCentury / 360.0)),
                            makeDoubleDouble(secondsPerJulianCentury))));

    const DoubleDoubleValue migrationStartSeconds = makeDoubleDouble(niceModelMigrationStartSeconds);
    const DoubleDoubleValue integralStartSeconds = maximumDoubleDouble(geologicalAgeSeconds, migrationStartSeconds);
    const DoubleDoubleValue migratedPhaseRadians = integrateNiceModelMigrationPhaseRadians(
        elements, integralStartSeconds, migrationEndSeconds, referenceJ2000Seconds);

    DoubleDoubleValue phaseOffsetRadians = negateDoubleDouble(migratedPhaseRadians);
    if (compareDoubleDouble(geologicalAgeSeconds, migrationStartSeconds) < 0) {
        const DoubleDoubleValue preMigrationDeltaSeconds =
            subtractDoubleDouble(geologicalAgeSeconds, migrationStartSeconds);
        const double earlyAxisRatio =
            elements.semimajorAxisAstronomicalUnits / elements.earlyNiceModelSemimajorAxisAstronomicalUnits;
        const double earlyRateRevolutionsPerSecond =
            (modernRateRadiansPerSecond * earlyAxisRatio * std::sqrt(earlyAxisRatio)) / orbitalRevolutionRadians;
        phaseOffsetRadians = addDoubleDouble(
            phaseOffsetRadians, wrapRevolutionsToMinusPiPiDoubleDouble(multiplyDoubleDouble(
                                    preMigrationDeltaSeconds, makeDoubleDouble(earlyRateRevolutionsPerSecond))));
    }

    return convertWrappedAngleToMinusPiPiDouble(
        wrapAngleToMinusPiPiDoubleDouble(addDoubleDouble(phaseAtMigrationEndRadians, phaseOffsetRadians)));
}

} // namespace

SolarSystemEphemerisState evaluateSolarSystemEphemeris(const PlanetaryOrbitConfiguration& configuration,
                                                       const time::SimulationClock& elapsedSimulationClock,
                                                       const PlanetaryAstronomyState& planet) noexcept {
    using namespace math;
    const time::SimulationClock clampedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    const DoubleDoubleValue elapsedSeconds = maximumDoubleDouble(
        makeDoubleDoubleFromSum(clampedClock.epochSeconds, clampedClock.localSeconds), makeDoubleDouble(0.0));
    const DoubleDoubleValue geologicalAgeSeconds =
        addDoubleDouble(makeDoubleDouble(std::max(0.0, configuration.initialEpochAgeSeconds)), elapsedSeconds);
    const DoubleDoubleValue referenceJ2000Seconds =
        addDoubleDouble(makeDoubleDouble(chronology::planetGenerationEnd.epochSeconds),
                        makeDoubleDouble(solsticeOffsetBeforeJ2000Seconds));
    const DoubleDoubleValue secondsFromJ2000 = subtractDoubleDouble(geologicalAgeSeconds, referenceJ2000Seconds);
    const double geologicalAgeScalarSeconds = toDoubleValue(geologicalAgeSeconds);
    const double referenceJ2000ScalarSeconds = toDoubleValue(referenceJ2000Seconds);
    const double boundedCenturies =
        evaluateBoundedCenturiesFromJ2000(geologicalAgeScalarSeconds, referenceJ2000ScalarSeconds);

    // Convert Earth's tropical longitude (measured from precessing equinox of date) into the fixed J2000 sidereal
    // ecliptic shared by Standish (1992) Table 1 planets (Capitaine et al. 2003 IAU precession), eliminating the
    // +50.29"/yr tropical-vs-sidereal drift, then precess J2000 directions back to equinox of date for planet-fixed.
    constexpr double earthSiderealYearSeconds = 365.256363004 * chronology::secondsPerJulianDay;
    const double clampedOrbitalPeriodSeconds = std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double precessionRevolutionsPerSecond =
        (1.0 / clampedOrbitalPeriodSeconds) - (1.0 / earthSiderealYearSeconds);
    const double precessionFromJ2000Radians =
        convertWrappedAngleToMinusPiPiDouble(wrapRevolutionsToMinusPiPiDoubleDouble(
            multiplyDoubleDouble(secondsFromJ2000, makeDoubleDouble(precessionRevolutionsPerSecond))));
    const double cosinePrecession = std::cos(precessionFromJ2000Radians);
    const double sinePrecession = std::sin(precessionFromJ2000Radians);
    const auto rotateJ2000ToEclipticOfDate = [cosinePrecession,
                                              sinePrecession](const Vector3Double& j2000Vector) noexcept {
        return Vector3Double{
            cosinePrecession * j2000Vector.coordinateX - sinePrecession * j2000Vector.coordinateY,
            sinePrecession * j2000Vector.coordinateX + cosinePrecession * j2000Vector.coordinateY,
            j2000Vector.coordinateZ,
        };
    };

    const double earthHeliocentricAstronomicalUnits = planet.sunDistanceMeters / astronomicalUnitMeters;
    const double earthJ2000SolarLongitudeRadians = planet.wrappedOrbitalLongitudeRadians - precessionFromJ2000Radians;
    const Vector3Double earthHeliocentricEcliptic{
        -earthHeliocentricAstronomicalUnits * std::cos(earthJ2000SolarLongitudeRadians),
        -earthHeliocentricAstronomicalUnits * std::sin(earthJ2000SolarLongitudeRadians),
        0.0,
    };
    const double sineObliquity = std::sin(planet.solarOrbit.axialObliquityRadians);
    const double cosineObliquity = std::cos(planet.solarOrbit.axialObliquityRadians);
    const double sineSpinPhase = std::sin(planet.wrappedSpinPhaseRadians);
    const double cosineSpinPhase = std::cos(planet.wrappedSpinPhaseRadians);

    SolarSystemEphemerisState result{};
    result.eclipticNorthDirectionUnit = normalizeVector(transformEclipticToPlanetFixed(
        {0.0, 0.0, 1.0}, sineObliquity, cosineObliquity, sineSpinPhase, cosineSpinPhase));
    const Vector3Double saturnRingNorthPlanetFixed =
        normalizeVector(transformEclipticToPlanetFixed(rotateJ2000ToEclipticOfDate(saturnRingNorthEclipticUnit),
                                                       sineObliquity, cosineObliquity, sineSpinPhase, cosineSpinPhase));

    for (std::size_t planetIndex = 0U; planetIndex < solarSystemVisiblePlanetCount; ++planetIndex) {
        const auto& elements = solarSystemPlanetElements[planetIndex];
        const double semimajorAxis = evaluatePlanetSemimajorAxisAstronomicalUnits(elements, geologicalAgeScalarSeconds,
                                                                                  referenceJ2000ScalarSeconds);
        const double eccentricity =
            std::clamp(elements.eccentricity + elements.eccentricityRatePerCentury * boundedCenturies, 0.0, 0.95);
        const double inclinationRadians =
            std::max(0.0, elements.inclinationDegrees + elements.inclinationRateDegreesPerCentury * boundedCenturies) *
            orbitalDegreesToRadians;
        const double meanLongitudeRadians =
            evaluateContinuousMeanLongitudeRadians(elements, geologicalAgeSeconds, referenceJ2000Seconds);
        const double perihelionLongitudeRadians = evaluateWrappedAngleFromRate(
            elements.perihelionLongitudeDegrees, elements.perihelionLongitudeRateDegreesPerCentury, secondsFromJ2000);
        const double ascendingNodeRadians =
            evaluateWrappedAngleFromRate(elements.ascendingNodeLongitudeDegrees,
                                         elements.ascendingNodeLongitudeRateDegreesPerCentury, secondsFromJ2000);
        const double meanAnomalyRadians =
            std::remainder(meanLongitudeRadians - perihelionLongitudeRadians, orbitalRevolutionRadians);
        const double eccentricAnomalyRadians = solveGeneralEccentricAnomaly(meanAnomalyRadians, eccentricity);

        const double alongEllipse = semimajorAxis * (std::cos(eccentricAnomalyRadians) - eccentricity);
        const double acrossEllipse =
            semimajorAxis * std::sqrt(1.0 - eccentricity * eccentricity) * std::sin(eccentricAnomalyRadians);
        const Vector3Double planetHeliocentric =
            projectOrbitalPlaneToEcliptic(alongEllipse, acrossEllipse, inclinationRadians, ascendingNodeRadians,
                                          perihelionLongitudeRadians - ascendingNodeRadians);
        const double heliocentricDistance = std::max(computeVectorLength(planetHeliocentric), 1.0e-5);
        const Vector3Double geocentricEcliptic = subtractVectors(planetHeliocentric, earthHeliocentricEcliptic);
        const double geocentricDistance = std::max(computeVectorLength(geocentricEcliptic), 1.0e-5);
        const Vector3Double geocentricUnitEcliptic = scaleVector(geocentricEcliptic, 1.0 / geocentricDistance);
        const Vector3Double heliocentricUnitEcliptic = scaleVector(planetHeliocentric, 1.0 / heliocentricDistance);

        const double cosinePhaseAngle =
            std::clamp(computeDotProduct(heliocentricUnitEcliptic, geocentricUnitEcliptic), -1.0, 1.0);
        const double phaseAngleRadians = std::acos(cosinePhaseAngle);

        double ringOpeningSine = 0.0;
        Vector3Double ringNorthPlanetFixed = result.eclipticNorthDirectionUnit;
        if (planetIndex == saturnPlanetIndex) {
            const double earthRingLatitudeSine =
                computeDotProduct(saturnRingNorthEclipticUnit, scaleVector(geocentricUnitEcliptic, -1.0));
            const double sunRingLatitudeSine =
                computeDotProduct(saturnRingNorthEclipticUnit, scaleVector(heliocentricUnitEcliptic, -1.0));
            ringOpeningSine = std::sqrt(std::max(0.0, earthRingLatitudeSine * sunRingLatitudeSine));
            ringNorthPlanetFixed = saturnRingNorthPlanetFixed;
        }

        const double apparentVisualMagnitude = evaluatePlanetaryApparentVisualMagnitude(
            planetIndex, elements.absoluteVisualMagnitude, heliocentricDistance, geocentricDistance, phaseAngleRadians,
            ringOpeningSine);
        const double apparentAngularRadiusRadians =
            std::asin(std::clamp(elements.meanRadiusMeters / (geocentricDistance * astronomicalUnitMeters), 0.0, 1.0));

        result.planets[planetIndex] = {
            .geocentricDirectionUnit = normalizeVector(
                transformEclipticToPlanetFixed(rotateJ2000ToEclipticOfDate(geocentricUnitEcliptic), sineObliquity,
                                               cosineObliquity, sineSpinPhase, cosineSpinPhase)),
            .heliocentricDistanceAstronomicalUnits = heliocentricDistance,
            .geocentricDistanceAstronomicalUnits = geocentricDistance,
            .apparentAngularRadiusRadians = apparentAngularRadiusRadians,
            .phaseAngleRadians = phaseAngleRadians,
            .illuminatedFraction = 0.5 * (1.0 + cosinePhaseAngle),
            .apparentVisualMagnitude = apparentVisualMagnitude,
            .ringOpeningSine = ringOpeningSine,
            .chromaticityLinearRgb = elements.chromaticityLinearRgb,
            .ringPlaneNorthDirectionUnit = ringNorthPlanetFixed,
        };
    }

    result.periodicComet = evaluatePeriodicCometState(geologicalAgeSeconds, earthHeliocentricEcliptic, sineObliquity,
                                                      cosineObliquity, sineSpinPhase, cosineSpinPhase,
                                                      configuration.astronomySeed, precessionFromJ2000Radians);
    result.galacticSupernova = evaluateGalacticSupernovaState(geologicalAgeSeconds, configuration.astronomySeed);
    const auto zodiacalDust = evaluateHadeanZodiacalDust(geologicalAgeScalarSeconds / chronology::secondsPerJulianYear);
    result.hadeanZodiacalDustBoost = zodiacalDust.densityBoostMultiplier;
    result.hadeanZodiacalDustWarmth = zodiacalDust.warmthFraction;
    return result;
}

} // namespace derivean::simulation::astronomy
