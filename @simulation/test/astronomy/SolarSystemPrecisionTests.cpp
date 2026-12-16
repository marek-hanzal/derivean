#include "SimulationTestSupport.hpp"

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/NiceModelMigrationEphemeris.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::test {

namespace {

struct JetPropulsionLaboratoryReferenceElements {
    double semimajorAxisAstronomicalUnits;
    double eccentricity;
    double inclinationDegrees;
    double meanLongitudeDegrees;
    double perihelionLongitudeDegrees;
    double ascendingNodeLongitudeDegrees;
};

// Verbatim NASA/JPL Standish Table 1 (1800-2050 AD, J2000 ecliptic & equinox) for independent check.
constexpr std::array<JetPropulsionLaboratoryReferenceElements, 7U> verbatimJetPropulsionLaboratoryTableOneJ2000{{
    {0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593},
    {0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255},
    {1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891},
    {5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909},
    {9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448},
    {19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503},
    {30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574},
}};

} // namespace

int runSolarSystemPrecisionTests() {
    using namespace astronomy;
    using namespace math;
    int failureCount = 0;
    constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    const auto configuration = makeInitialOrbitConfiguration();
    const DoubleDoubleValue referenceJ2000Seconds =
        addDoubleDouble(makeDoubleDouble(chronology::planetGenerationEnd.epochSeconds),
                        makeDoubleDouble(solsticeOffsetBeforeJ2000Seconds));

    // 1. Nice-model 8-subinterval vs 16-subinterval composite Gauss-Legendre quadrature across 450..750 Myr.
    {
        const DoubleDoubleValue migrationStartSeconds = makeDoubleDouble(niceModelMigrationStartSeconds);
        const DoubleDoubleValue migrationEndSeconds = makeDoubleDouble(niceModelMigrationEndSeconds);
        const DoubleDoubleValue migrationStartFromJ2000 =
            subtractDoubleDouble(migrationStartSeconds, referenceJ2000Seconds);
        const DoubleDoubleValue migrationEndFromJ2000 =
            subtractDoubleDouble(migrationEndSeconds, referenceJ2000Seconds);

        double maximumPhaseErrorDegrees = 0.0;
        double maximumDirectionErrorDegrees = 0.0;
        constexpr std::array<std::size_t, 4U> giantPlanetIndices{
            jupiterPlanetIndex,
            saturnPlanetIndex,
            uranusPlanetIndex,
            neptunePlanetIndex,
        };
        for (const std::size_t planetIndex : giantPlanetIndices) {
            const auto& elements = solarSystemPlanetElements[planetIndex];
            const DoubleDoubleValue phaseEightSubintervals = integrateNiceModelMigrationPhaseRadians(
                elements, migrationStartSeconds, migrationEndSeconds, referenceJ2000Seconds, 8U);
            const DoubleDoubleValue phaseSixteenSubintervals = integrateNiceModelMigrationPhaseRadians(
                elements, migrationStartSeconds, migrationEndSeconds, referenceJ2000Seconds, 16U);
            const double phaseErrorRadians =
                std::abs(toDoubleValue(subtractDoubleDouble(phaseEightSubintervals, phaseSixteenSubintervals)));
            maximumPhaseErrorDegrees = std::max(maximumPhaseErrorDegrees, phaseErrorRadians * radiansToDegrees);

            const DoubleDoubleValue endRevolutions = divideDoubleDouble(
                multiplyDoubleDouble(migrationEndFromJ2000,
                                     makeDoubleDouble(elements.meanLongitudeRateDegreesPerCentury / 360.0)),
                makeDoubleDouble(secondsPerJulianCentury));
            const DoubleDoubleValue phaseAtEndRadians =
                addDoubleDouble(makeDoubleDouble(elements.meanLongitudeDegrees * degreesToRadians),
                                wrapRevolutionsToMinusPiPiDoubleDouble(endRevolutions));

            const double boundedCenturies =
                evaluateBoundedCenturiesFromJ2000(niceModelMigrationStartSeconds, toDoubleValue(referenceJ2000Seconds));
            const double eccentricity =
                std::clamp(elements.eccentricity + elements.eccentricityRatePerCentury * boundedCenturies, 0.0, 0.95);
            const double inclinationRadians =
                std::max(0.0,
                         elements.inclinationDegrees + elements.inclinationRateDegreesPerCentury * boundedCenturies) *
                degreesToRadians;
            const double centuriesDelta = toDoubleValue(migrationStartFromJ2000) / secondsPerJulianCentury;
            const double perihelionRadians =
                std::remainder((elements.perihelionLongitudeDegrees +
                                elements.perihelionLongitudeRateDegreesPerCentury * centuriesDelta) *
                                   degreesToRadians,
                               orbitalRevolutionRadians);
            const double nodeRadians =
                std::remainder((elements.ascendingNodeLongitudeDegrees +
                                elements.ascendingNodeLongitudeRateDegreesPerCentury * centuriesDelta) *
                                   degreesToRadians,
                               orbitalRevolutionRadians);

            const auto evaluateDirectionForPhase = [&](const DoubleDoubleValue& migratedPhase) {
                const double meanLongitude = convertWrappedAngleToMinusPiPiDouble(
                    wrapAngleToMinusPiPiDoubleDouble(subtractDoubleDouble(phaseAtEndRadians, migratedPhase)));
                const double meanAnomaly = std::remainder(meanLongitude - perihelionRadians, orbitalRevolutionRadians);
                const double eccentricAnomaly = solveGeneralEccentricAnomaly(meanAnomaly, eccentricity);
                const double alongEllipse = std::cos(eccentricAnomaly) - eccentricity;
                const double acrossEllipse = std::sqrt(1.0 - eccentricity * eccentricity) * std::sin(eccentricAnomaly);
                return normalizeVector(projectOrbitalPlaneToEcliptic(alongEllipse, acrossEllipse, inclinationRadians,
                                                                     nodeRadians, perihelionRadians - nodeRadians));
            };
            const Vector3Double directionEight = evaluateDirectionForPhase(phaseEightSubintervals);
            const Vector3Double directionSixteen = evaluateDirectionForPhase(phaseSixteenSubintervals);
            const double cosineDifference = std::clamp(computeDotProduct(directionEight, directionSixteen), -1.0, 1.0);
            const double directionErrorDegrees = std::acos(cosineDifference) * radiansToDegrees;
            maximumDirectionErrorDegrees = std::max(maximumDirectionErrorDegrees, directionErrorDegrees);
        }

        requireSimulationCondition(
            failureCount, maximumPhaseErrorDegrees < 1.0e-5 && maximumDirectionErrorDegrees < 1.0e-5,
            "Nice-model 8 vs 16 sub-interval quadrature converges within < 1e-5 deg phase and direction");
    }

    // 2. C^1 continuity across niceModelMigrationEndSeconds (750 Myr +/- 8 s) on all 7 planets.
    {
        const auto skyBefore = evaluatePlanetSkyAstronomy(configuration, {niceModelMigrationEndSeconds, -8.0});
        const auto skyAtBoundary = evaluatePlanetSkyAstronomy(configuration, {niceModelMigrationEndSeconds, 0.0});
        const auto skyAfter = evaluatePlanetSkyAstronomy(configuration, {niceModelMigrationEndSeconds, +8.0});

        constexpr double astronomicalUnitKilometers = astronomicalUnitMeters / 1000.0;
        double maximumRadiusJumpKilometers = 0.0;
        double maximumDirectionSlopeJumpDegrees = 0.0;
        for (std::size_t planetIndex = 0U; planetIndex < solarSystemVisiblePlanetCount; ++planetIndex) {
            const double radiusBefore =
                skyBefore.solarSystem.planets[planetIndex].heliocentricDistanceAstronomicalUnits;
            const double radiusBoundary =
                skyAtBoundary.solarSystem.planets[planetIndex].heliocentricDistanceAstronomicalUnits;
            const double radiusAfter = skyAfter.solarSystem.planets[planetIndex].heliocentricDistanceAstronomicalUnits;
            const double radiusSecondDifferenceKilometers =
                std::abs((radiusBoundary - radiusBefore) - (radiusAfter - radiusBoundary)) * astronomicalUnitKilometers;
            maximumRadiusJumpKilometers = std::max(maximumRadiusJumpKilometers, radiusSecondDifferenceKilometers);

            const double stepBeforeDegrees =
                std::acos(std::clamp(
                    computeDotProduct(skyBefore.solarSystem.planets[planetIndex].geocentricDirectionUnit,
                                      skyAtBoundary.solarSystem.planets[planetIndex].geocentricDirectionUnit),
                    -1.0, 1.0)) *
                radiansToDegrees;
            const double stepAfterDegrees =
                std::acos(
                    std::clamp(computeDotProduct(skyAtBoundary.solarSystem.planets[planetIndex].geocentricDirectionUnit,
                                                 skyAfter.solarSystem.planets[planetIndex].geocentricDirectionUnit),
                               -1.0, 1.0)) *
                radiansToDegrees;
            maximumDirectionSlopeJumpDegrees =
                std::max(maximumDirectionSlopeJumpDegrees, std::abs(stepAfterDegrees - stepBeforeDegrees));
        }

        requireSimulationCondition(
            failureCount, maximumRadiusJumpKilometers < 50.0 && maximumDirectionSlopeJumpDegrees < 1.0e-4,
            "All 7 planets maintain C^1 radius (< 50 km) and direction continuity across 750 Myr +/- 8 s");
    }

    // 3. Exact verbatim NASA/JPL Table 1 (1800-2050 AD) J2000 reference positions (< 1e-6 deg).
    {
        const auto j2000Sky = evaluatePlanetSkyAstronomy(
            configuration, {chronology::planetGenerationEnd.epochSeconds, solsticeOffsetBeforeJ2000Seconds});
        const double earthAstronomicalUnits = j2000Sky.planet.sunDistanceMeters / astronomicalUnitMeters;
        const Vector3Double earthHeliocentric{
            -earthAstronomicalUnits * std::cos(j2000Sky.planet.wrappedOrbitalLongitudeRadians),
            -earthAstronomicalUnits * std::sin(j2000Sky.planet.wrappedOrbitalLongitudeRadians),
            0.0,
        };
        const double sineObliquity = std::sin(j2000Sky.planet.solarOrbit.axialObliquityRadians);
        const double cosineObliquity = std::cos(j2000Sky.planet.solarOrbit.axialObliquityRadians);
        const double sineSpinPhase = std::sin(j2000Sky.planet.wrappedSpinPhaseRadians);
        const double cosineSpinPhase = std::cos(j2000Sky.planet.wrappedSpinPhaseRadians);

        double maximumJ2000DirectionErrorDegrees = 0.0;
        double maximumJ2000RadiusErrorAstronomicalUnits = 0.0;
        for (std::size_t planetIndex = 0U; planetIndex < solarSystemVisiblePlanetCount; ++planetIndex) {
            const auto& reference = verbatimJetPropulsionLaboratoryTableOneJ2000[planetIndex];
            const double meanAnomalyRadians = std::remainder(
                (reference.meanLongitudeDegrees - reference.perihelionLongitudeDegrees) * degreesToRadians,
                orbitalRevolutionRadians);
            const double eccentricAnomalyRadians =
                solveGeneralEccentricAnomaly(meanAnomalyRadians, reference.eccentricity);
            const double alongEllipse =
                reference.semimajorAxisAstronomicalUnits * (std::cos(eccentricAnomalyRadians) - reference.eccentricity);
            const double acrossEllipse = reference.semimajorAxisAstronomicalUnits *
                                         std::sqrt(1.0 - reference.eccentricity * reference.eccentricity) *
                                         std::sin(eccentricAnomalyRadians);
            const double argumentOfPerihelionRadians =
                (reference.perihelionLongitudeDegrees - reference.ascendingNodeLongitudeDegrees) * degreesToRadians;
            const Vector3Double expectedHeliocentric = projectOrbitalPlaneToEcliptic(
                alongEllipse, acrossEllipse, reference.inclinationDegrees * degreesToRadians,
                reference.ascendingNodeLongitudeDegrees * degreesToRadians, argumentOfPerihelionRadians);
            const double expectedRadius = computeVectorLength(expectedHeliocentric);
            const Vector3Double expectedGeocentricPlanetFixed = normalizeVector(transformEclipticToPlanetFixed(
                normalizeVector(subtractVectors(expectedHeliocentric, earthHeliocentric)), sineObliquity,
                cosineObliquity, sineSpinPhase, cosineSpinPhase));

            const auto& actual = j2000Sky.solarSystem.planets[planetIndex];
            maximumJ2000RadiusErrorAstronomicalUnits =
                std::max(maximumJ2000RadiusErrorAstronomicalUnits,
                         std::abs(actual.heliocentricDistanceAstronomicalUnits - expectedRadius));
            const double cosineAngle =
                std::clamp(computeDotProduct(actual.geocentricDirectionUnit, expectedGeocentricPlanetFixed), -1.0, 1.0);
            maximumJ2000DirectionErrorDegrees =
                std::max(maximumJ2000DirectionErrorDegrees, std::acos(cosineAngle) * radiansToDegrees);
        }

        requireSimulationCondition(failureCount,
                                   maximumJ2000DirectionErrorDegrees < 1.0e-6 &&
                                       maximumJ2000RadiusErrorAstronomicalUnits < 1.0e-9,
                                   "All 7 planets match verbatim NASA/JPL Table 1 J2000 positions within < 1e-6 deg");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
