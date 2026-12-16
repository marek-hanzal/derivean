#include "astronomy/fn/SolarSystemEphemeris.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/fn/PeriodicCometEphemeris.hpp"
#include "astronomy/fn/SolarSystemPhotometry.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::astronomy {
namespace {

// 8-point Gauss-Legendre nodes and weights on [-1, 1] for C^2 Nice-model mean-motion integration.
constexpr std::array<double, 8U> gaussLegendreNodes{
    -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
    0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623,
};
constexpr std::array<double, 8U> gaussLegendreWeights{
    0.10122853629037626, 0.22238103445337447, 0.31370664587788729, 0.36268378337836198,
    0.36268378337836198, 0.31370664587788729, 0.22238103445337447, 0.10122853629037626,
};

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
    const double ageSeconds = toDoubleValue(geologicalAgeSeconds);
    const bool migratesInEarlyEpoch = std::abs(elements.earlyNiceModelSemimajorAxisAstronomicalUnits -
                                               elements.semimajorAxisAstronomicalUnits) > 1.0e-9;
    if (!migratesInEarlyEpoch || ageSeconds >= niceModelMigrationEndSeconds) {
        return evaluateWrappedAngleFromRate(elements.meanLongitudeDegrees, elements.meanLongitudeRateDegreesPerCentury,
                                            secondsFromJ2000);
    }

    const DoubleDoubleValue migrationEndFromJ2000 =
        subtractDoubleDouble(makeDoubleDouble(niceModelMigrationEndSeconds), referenceJ2000Seconds);
    const DoubleDoubleValue phaseAtMigrationEndRadians =
        addDoubleDouble(makeDoubleDouble(elements.meanLongitudeDegrees * orbitalDegreesToRadians),
                        wrapRevolutionsToMinusPiPiDoubleDouble(divideDoubleDouble(
                            multiplyDoubleDouble(migrationEndFromJ2000,
                                                 makeDoubleDouble(elements.meanLongitudeRateDegreesPerCentury / 360.0)),
                            makeDoubleDouble(secondsPerJulianCentury))));

    const double integralStartSeconds = std::max(ageSeconds, niceModelMigrationStartSeconds);
    const double halfSpanSeconds = 0.5 * (niceModelMigrationEndSeconds - integralStartSeconds);
    const double midpointSeconds = 0.5 * (niceModelMigrationEndSeconds + integralStartSeconds);
    double migratedPhaseRadians = 0.0;
    for (std::size_t quadratureIndex = 0U; quadratureIndex < gaussLegendreNodes.size(); ++quadratureIndex) {
        const double sampleAgeSeconds = midpointSeconds + halfSpanSeconds * gaussLegendreNodes[quadratureIndex];
        const double sampleSemimajorAxis =
            evaluateNiceModelSemimajorAxisAstronomicalUnits(elements.earlyNiceModelSemimajorAxisAstronomicalUnits,
                                                            elements.semimajorAxisAstronomicalUnits, sampleAgeSeconds);
        const double axisRatio = elements.semimajorAxisAstronomicalUnits / sampleSemimajorAxis;
        migratedPhaseRadians +=
            gaussLegendreWeights[quadratureIndex] * modernRateRadiansPerSecond * axisRatio * std::sqrt(axisRatio);
    }
    migratedPhaseRadians *= halfSpanSeconds;

    DoubleDoubleValue phaseOffsetRadians = makeDoubleDouble(-migratedPhaseRadians);
    if (ageSeconds < niceModelMigrationStartSeconds) {
        const DoubleDoubleValue preMigrationDeltaSeconds =
            subtractDoubleDouble(geologicalAgeSeconds, makeDoubleDouble(niceModelMigrationStartSeconds));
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

double evaluateNiceModelSemimajorAxisAstronomicalUnits(double earlySemimajorAxisAstronomicalUnits,
                                                       double modernSemimajorAxisAstronomicalUnits,
                                                       double geologicalAgeSeconds) noexcept {
    if (geologicalAgeSeconds <= niceModelMigrationStartSeconds) {
        return earlySemimajorAxisAstronomicalUnits;
    }
    if (geologicalAgeSeconds >= niceModelMigrationEndSeconds) {
        return modernSemimajorAxisAstronomicalUnits;
    }
    const double normalizedProgress = (geologicalAgeSeconds - niceModelMigrationStartSeconds) /
                                      (niceModelMigrationEndSeconds - niceModelMigrationStartSeconds);
    const double smoothWeight = normalizedProgress * normalizedProgress * normalizedProgress *
                                (normalizedProgress * (6.0 * normalizedProgress - 15.0) + 10.0);
    return earlySemimajorAxisAstronomicalUnits +
           (modernSemimajorAxisAstronomicalUnits - earlySemimajorAxisAstronomicalUnits) * smoothWeight;
}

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
    const double centuriesFromJ2000 = toDoubleValue(secondsFromJ2000) / secondsPerJulianCentury;
    // Bound linear secular perturbations smoothly to +/-3 centuries around J2000 so elements match
    // Standish (1992) Table 1 near J2000 while staying physically bounded across 4.568 Gyr.
    const double boundedCenturies = 3.0 * std::tanh(centuriesFromJ2000 / 3.0);

    const double earthHeliocentricAstronomicalUnits = planet.sunDistanceMeters / astronomicalUnitMeters;
    const Vector3Double earthHeliocentricEcliptic{
        -earthHeliocentricAstronomicalUnits * std::cos(planet.wrappedOrbitalLongitudeRadians),
        -earthHeliocentricAstronomicalUnits * std::sin(planet.wrappedOrbitalLongitudeRadians),
        0.0,
    };
    const double sineObliquity = std::sin(planet.solarOrbit.axialObliquityRadians);
    const double cosineObliquity = std::cos(planet.solarOrbit.axialObliquityRadians);
    const double sineSpinPhase = std::sin(planet.wrappedSpinPhaseRadians);
    const double cosineSpinPhase = std::cos(planet.wrappedSpinPhaseRadians);

    SolarSystemEphemerisState result{};
    result.eclipticNorthDirectionUnit = normalizeVector(transformEclipticToPlanetFixed(
        {0.0, 0.0, 1.0}, sineObliquity, cosineObliquity, sineSpinPhase, cosineSpinPhase));
    const Vector3Double saturnRingNorthPlanetFixed = normalizeVector(transformEclipticToPlanetFixed(
        saturnRingNorthEclipticUnit, sineObliquity, cosineObliquity, sineSpinPhase, cosineSpinPhase));

    const double geologicalAgeScalarSeconds = toDoubleValue(geologicalAgeSeconds);
    for (std::size_t planetIndex = 0U; planetIndex < solarSystemVisiblePlanetCount; ++planetIndex) {
        const auto& elements = solarSystemPlanetElements[planetIndex];
        const double baseSemimajorAxis = evaluateNiceModelSemimajorAxisAstronomicalUnits(
            elements.earlyNiceModelSemimajorAxisAstronomicalUnits, elements.semimajorAxisAstronomicalUnits,
            geologicalAgeScalarSeconds);
        const double semimajorAxis = baseSemimajorAxis + (geologicalAgeScalarSeconds >= niceModelMigrationEndSeconds
                                                              ? elements.semimajorAxisRatePerCentury * boundedCenturies
                                                              : 0.0);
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
            .geocentricDirectionUnit = normalizeVector(transformEclipticToPlanetFixed(
                geocentricUnitEcliptic, sineObliquity, cosineObliquity, sineSpinPhase, cosineSpinPhase)),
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
                                                      cosineObliquity, sineSpinPhase, cosineSpinPhase);
    return result;
}

} // namespace derivean::simulation::astronomy
