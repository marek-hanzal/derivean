#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/OrbitalGeometryMath.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/fn/SolarSystemEphemeris.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "kepler-orbit/fn/SolveEccentricAnomaly.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runDeluxeNightSkyTests();
int runSolarSystemPrecisionTests();

int runSolarSystemEphemerisTests() {
    using namespace astronomy;
    using namespace math;
    int failureCount = 0;

    // 1. High-eccentricity Halley/bisection Kepler solver accuracy across e in [0, 0.9999] (zero NaN).
    {
        double maximumResidualRadians = 0.0;
        bool allFinite = true;
        constexpr double eccentricities[]{0.0, 0.0167, 0.0934, 0.2056, 0.65, 0.925, 0.99, 0.9999};
        for (const double eccentricity : eccentricities) {
            for (int stepIndex = -180; stepIndex <= 180; ++stepIndex) {
                const double meanAnomaly = (static_cast<double>(stepIndex) / 180.0) * std::numbers::pi;
                const double eccentricAnomaly = solveEccentricAnomaly(meanAnomaly, eccentricity);
                const double generalEccentricAnomaly = solveGeneralEccentricAnomaly(meanAnomaly, eccentricity);
                allFinite &= std::isfinite(eccentricAnomaly) && std::isfinite(generalEccentricAnomaly) &&
                             eccentricAnomaly == generalEccentricAnomaly;
                const double residual = std::abs(eccentricAnomaly - eccentricity * std::sin(eccentricAnomaly) -
                                                 std::remainder(meanAnomaly, 2.0 * std::numbers::pi));
                maximumResidualRadians = std::max(maximumResidualRadians, residual);
            }
        }
        requireSimulationCondition(failureCount, allFinite && maximumResidualRadians < 1.0e-12,
                                   "Kepler solveEccentricAnomaly never returns NaN and converges < 1e-12 rad up to "
                                   "e=0.9999");
    }

    const auto configuration = makeInitialOrbitConfiguration();
    const double modernEpochSeconds = chronology::planetGenerationEnd.epochSeconds;

    // 2. Inferior planet solar elongations (Venus < 48 deg, Mercury < 28.5 deg) & Mars opposition brightness ratio.
    {
        double maximumVenusElongationDegrees = 0.0;
        double maximumMercuryElongationDegrees = 0.0;
        double minimumMarsDistance = 100.0;
        double maximumMarsDistance = 0.0;
        double brightestMarsMagnitude = 100.0;
        double faintestMarsMagnitude = -100.0;
        constexpr double radiansToDegrees = 180.0 / std::numbers::pi;

        for (int dayIndex = 0; dayIndex < 900; dayIndex += 3) {
            const double offsetSeconds = static_cast<double>(dayIndex) * chronology::secondsPerJulianDay;
            const auto sky = evaluatePlanetSkyAstronomy(configuration, {modernEpochSeconds, offsetSeconds});
            const Vector3Double sunDirection = sky.planet.sunDirectionUnit;

            const double venusCosine = std::clamp(
                computeDotProduct(sky.solarSystem.planets[venusPlanetIndex].geocentricDirectionUnit, sunDirection),
                -1.0, 1.0);
            const double mercuryCosine = std::clamp(
                computeDotProduct(sky.solarSystem.planets[mercuryPlanetIndex].geocentricDirectionUnit, sunDirection),
                -1.0, 1.0);
            maximumVenusElongationDegrees =
                std::max(maximumVenusElongationDegrees, std::acos(venusCosine) * radiansToDegrees);
            maximumMercuryElongationDegrees =
                std::max(maximumMercuryElongationDegrees, std::acos(mercuryCosine) * radiansToDegrees);

            const auto& mars = sky.solarSystem.planets[marsPlanetIndex];
            minimumMarsDistance = std::min(minimumMarsDistance, mars.geocentricDistanceAstronomicalUnits);
            maximumMarsDistance = std::max(maximumMarsDistance, mars.geocentricDistanceAstronomicalUnits);
            brightestMarsMagnitude = std::min(brightestMarsMagnitude, mars.apparentVisualMagnitude);
            faintestMarsMagnitude = std::max(faintestMarsMagnitude, mars.apparentVisualMagnitude);
        }

        const double marsOppositionToConjunctionFluxRatio =
            std::pow(10.0, -0.4 * (brightestMarsMagnitude - faintestMarsMagnitude));
        requireSimulationCondition(failureCount,
                                   maximumVenusElongationDegrees > 44.0 && maximumVenusElongationDegrees < 48.0 &&
                                       maximumMercuryElongationDegrees > 18.0 && maximumMercuryElongationDegrees < 28.5,
                                   "Venus (< 48 deg) and Mercury (< 28.5 deg) stay within physical elongation bounds");
        requireSimulationCondition(failureCount,
                                   minimumMarsDistance < 0.75 && maximumMarsDistance > 2.35 &&
                                       brightestMarsMagnitude < -1.0 && faintestMarsMagnitude > 1.3 &&
                                       marsOppositionToConjunctionFluxRatio > 15.0,
                                   "Mars opposition vs conjunction distance and Mallama-Hilton flux ratio (> 15x)");
    }

    // 3. Outer giant ecliptic latitude (< 3 deg) and photometric ordering at modern J2000 epoch.
    {
        double maximumJupiterLatitudeDegrees = 0.0;
        double maximumSaturnLatitudeDegrees = 0.0;
        constexpr double radiansToDegrees = 180.0 / std::numbers::pi;
        for (int monthIndex = 0; monthIndex < 360; monthIndex += 4) {
            const double offsetSeconds = static_cast<double>(monthIndex) * 30.0 * chronology::secondsPerJulianDay;
            const auto sky = evaluatePlanetSkyAstronomy(configuration, {modernEpochSeconds, offsetSeconds});
            const Vector3Double eclipticNorth = sky.solarSystem.eclipticNorthDirectionUnit;
            const double jupiterLatitude =
                std::abs(std::asin(
                    std::clamp(computeDotProduct(sky.solarSystem.planets[jupiterPlanetIndex].geocentricDirectionUnit,
                                                 eclipticNorth),
                               -1.0, 1.0))) *
                radiansToDegrees;
            const double saturnLatitude =
                std::abs(std::asin(
                    std::clamp(computeDotProduct(sky.solarSystem.planets[saturnPlanetIndex].geocentricDirectionUnit,
                                                 eclipticNorth),
                               -1.0, 1.0))) *
                radiansToDegrees;
            maximumJupiterLatitudeDegrees = std::max(maximumJupiterLatitudeDegrees, jupiterLatitude);
            maximumSaturnLatitudeDegrees = std::max(maximumSaturnLatitudeDegrees, saturnLatitude);
        }

        const auto modernSky = evaluatePlanetSkyAstronomy(configuration, {modernEpochSeconds, 0.0});
        const auto& planets = modernSky.solarSystem.planets;
        requireSimulationCondition(failureCount,
                                   maximumJupiterLatitudeDegrees < 2.0 && maximumSaturnLatitudeDegrees < 3.0,
                                   "Jupiter (< 2 deg) and Saturn (< 3 deg) geocentric ecliptic latitudes stay bounded");
        requireSimulationCondition(
            failureCount,
            planets[venusPlanetIndex].apparentVisualMagnitude < planets[jupiterPlanetIndex].apparentVisualMagnitude &&
                planets[jupiterPlanetIndex].apparentVisualMagnitude <
                    planets[saturnPlanetIndex].apparentVisualMagnitude &&
                planets[saturnPlanetIndex].apparentVisualMagnitude <
                    planets[uranusPlanetIndex].apparentVisualMagnitude &&
                planets[uranusPlanetIndex].apparentVisualMagnitude <
                    planets[neptunePlanetIndex].apparentVisualMagnitude &&
                planets[saturnPlanetIndex].ringOpeningSine >= 0.0 && planets[saturnPlanetIndex].ringOpeningSine <= 0.55,
            "Modern J2000 planetary magnitude hierarchy (Venus < Jupiter < Saturn < Uranus < Neptune) and Saturn tilt");
    }

    // 4. Deep-Time 0 -> 4.568 Gyr Nice-model smoothness, finite invariants, and SimulationClock split invariance.
    {
        bool allValidAcrossDeepTime = true;
        constexpr double agesBillionYears[]{0.0, 0.25, 0.45, 0.55, 0.60, 0.65, 0.75, 1.5, 3.0, 4.568};
        for (const double ageBillionYears : agesBillionYears) {
            const double ageSeconds = ageBillionYears * 1.0e9 * chronology::secondsPerJulianYear;
            const auto sky = evaluatePlanetSkyAstronomy(configuration, {ageSeconds, 0.0});
            for (const auto& planet : sky.solarSystem.planets) {
                const double unitLength = computeVectorLength(planet.geocentricDirectionUnit);
                allValidAcrossDeepTime &= std::isfinite(unitLength) && std::abs(unitLength - 1.0) < 1.0e-12 &&
                                          std::isfinite(planet.apparentVisualMagnitude) &&
                                          std::isfinite(planet.apparentAngularRadiusRadians) &&
                                          planet.apparentAngularRadiusRadians > 0.0 &&
                                          planet.heliocentricDistanceAstronomicalUnits > 0.25 &&
                                          planet.geocentricDistanceAstronomicalUnits > 0.01;
            }
            const auto& comet = sky.solarSystem.periodicComet;
            allValidAcrossDeepTime &= std::isfinite(comet.heliocentricDistanceAstronomicalUnits) &&
                                      std::isfinite(comet.activityIntensity) && comet.activityIntensity >= 0.0;
        }

        const double modernNeptuneTarget = solarSystemPlanetElements[neptunePlanetIndex].semimajorAxisAstronomicalUnits;
        const double earlyNeptuneAxis = evaluateNiceModelSemimajorAxisAstronomicalUnits(16.5, modernNeptuneTarget, 0.0);
        const double midNeptuneAxis = evaluateNiceModelSemimajorAxisAstronomicalUnits(
            16.5, modernNeptuneTarget, 600.0e6 * chronology::secondsPerJulianYear);
        const double modernNeptuneAxis =
            evaluateNiceModelSemimajorAxisAstronomicalUnits(16.5, modernNeptuneTarget, modernEpochSeconds);
        const auto splitOne = evaluatePlanetSkyAstronomy(configuration, {modernEpochSeconds, 0.01});
        const auto splitTwo = evaluatePlanetSkyAstronomy(configuration, {modernEpochSeconds + 32.0, -31.99});
        const double splitDifference = computeVectorLength(
            subtractVectors(splitOne.solarSystem.planets[mercuryPlanetIndex].geocentricDirectionUnit,
                            splitTwo.solarSystem.planets[mercuryPlanetIndex].geocentricDirectionUnit));
        requireSimulationCondition(failureCount,
                                   allValidAcrossDeepTime && std::abs(earlyNeptuneAxis - 16.5) < 1.0e-12 &&
                                       midNeptuneAxis > 22.0 && midNeptuneAxis < 24.5 &&
                                       std::abs(modernNeptuneAxis - modernNeptuneTarget) < 1.0e-12 &&
                                       splitDifference < 1.0e-12,
                                   "Deep-Time 0..4.568 Gyr Nice-model smoothness, finiteness, and split-clock parity");
    }

    // 5. Seed-driven Periodic Great Comet anti-sunward ion tail orthogonality, aphelion shutoff, and seed inactivity.
    {
        auto activeCometConfiguration = configuration;
        activeCometConfiguration.astronomySeed = 2U;
        const auto activeSky = evaluatePlanetSkyAstronomy(activeCometConfiguration, {modernEpochSeconds, 0.0});
        const auto& activeComet = activeSky.solarSystem.periodicComet;
        const double tailOrthogonalityError =
            std::abs(computeDotProduct(activeComet.geocentricDirectionUnit, activeComet.antiSunwardTailAxisUnit));
        const double awayFromSunProjection = computeDotProduct(activeComet.antiSunwardTailAxisUnit,
                                                               scaleVector(activeSky.planet.sunDirectionUnit, -1.0));

        const double halfPeriodSeconds = 10.92 * chronology::secondsPerJulianYear;
        const auto aphelionSky =
            evaluatePlanetSkyAstronomy(activeCometConfiguration, {modernEpochSeconds, halfPeriodSeconds});
        const auto& aphelionComet = aphelionSky.solarSystem.periodicComet;

        auto inactiveCometConfiguration = configuration;
        inactiveCometConfiguration.astronomySeed = 0U;
        const auto inactiveSky = evaluatePlanetSkyAstronomy(inactiveCometConfiguration, {modernEpochSeconds, 0.0});

        requireSimulationCondition(
            failureCount,
            activeComet.heliocentricDistanceAstronomicalUnits < 1.3 && activeComet.activityIntensity > 0.15 &&
                activeComet.apparentTailLengthRadians > 0.02 && tailOrthogonalityError < 1.0e-12 &&
                awayFromSunProjection > 0.0 && aphelionComet.heliocentricDistanceAstronomicalUnits > 10.0 &&
                aphelionComet.activityIntensity == 0.0 &&
                inactiveSky.solarSystem.periodicComet.activityIntensity == 0.0,
            "Seed-driven Great Comet anti-sunward ion tail orthogonality, aphelion zeroing, and inactive-seed check");
    }

    failureCount += runDeluxeNightSkyTests();
    failureCount += runSolarSystemPrecisionTests();
    return failureCount;
}

} // namespace derivean::simulation::test
