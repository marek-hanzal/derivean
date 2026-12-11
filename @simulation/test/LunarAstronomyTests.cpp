#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "lunar-observation/fn/ComputeIlluminatedLunarDiscFraction.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

int runEclipseAstronomyTests();

int runLunarAstronomyTests() {
    using namespace astronomy;
    using namespace math;
    constexpr double radiusMeters = 6'371'000.0;
    constexpr double radiansToDiameterDegrees = 360.0 / std::numbers::pi;
    const PlanetaryOrbitConfiguration reference{};
    const auto young = evaluatePlanetSkyAstronomy(reference, {});
    auto modernConfiguration = reference;
    modernConfiguration.initialEpochAgeSeconds = reference.tidalCalibrationHorizonSeconds;
    const auto modern = evaluatePlanetSkyAstronomy(modernConfiguration, {});

    const auto towardMoon = normalizeVector(young.moon.earthCenteredPositionMeters);
    const auto nearObservation = observeMoon(young, scaleVector(towardMoon, radiusMeters));
    const auto farObservation = observeMoon(young, scaleVector(towardMoon, -radiusMeters));
    const auto sideways = normalizeVector(computeCrossProduct({0.0, 1.0, 0.0}, towardMoon));
    const auto displacedObservation = observeMoon(young, scaleVector(sideways, radiusMeters));
    const auto modernObservation = observeMoon(modern, {});
    const double youngDiameter = nearObservation.angularRadiusRadians * radiansToDiameterDegrees;
    const double modernDiameter = modernObservation.angularRadiusRadians * radiansToDiameterDegrees;
    const double topocentricParallaxRadians =
        std::acos(computeDotProduct(towardMoon, displacedObservation.directionUnit));
    const bool parallax =
        youngDiameter > 9.0 && youngDiameter < 12.0 && modernDiameter > 0.47 && modernDiameter < 0.56 &&
        nearObservation.angularRadiusRadians > farObservation.angularRadiusRadians &&
        std::abs(topocentricParallaxRadians -
                 std::atan2(radiusMeters, computeVectorLength(young.moon.earthCenteredPositionMeters))) < 1.0e-12;
    const bool periods = young.moon.siderealPeriodSeconds > 10.0 * 3600 &&
                         young.moon.siderealPeriodSeconds < 12.0 * 3600 &&
                         std::abs(modern.moon.siderealPeriodSeconds / chronology::secondsPerJulianDay - 27.3217) < 0.08;

    const auto verifyPhases = [](const PlanetaryOrbitConfiguration& configuration, double periodSeconds) {
        constexpr std::array expectedFraction{0.0, 0.5, 1.0, 0.5};
        std::array bestError{1.0, 1.0, 1.0, 1.0};
        constexpr int intervalCount = 360;
        for (int interval = 0; interval <= intervalCount; ++interval) {
            const auto sky =
                evaluatePlanetSkyAstronomy(configuration, {1.12 * periodSeconds * interval / intervalCount});
            const auto moon = observeMoon(sky, {});
            const auto namedPhase = static_cast<std::size_t>(moon.phase);
            if (namedPhase % 2 == 0) {
                auto& error = bestError[namedPhase / 2];
                error = std::min(error, std::abs(moon.illuminatedFraction - expectedFraction[namedPhase / 2]));
            }
        }
        return std::ranges::all_of(bestError, [](double error) {
            return error < 0.012;
        });
    };
    const bool phases = verifyPhases(reference, young.moon.siderealPeriodSeconds) &&
                        verifyPhases(modernConfiguration, modern.moon.siderealPeriodSeconds);

    const double deepEpoch = 4.568e9 * chronology::secondsPerJulianYear;
    const auto sameInstant = evaluatePlanetSkyAstronomy(reference, {deepEpoch, 0.01});
    const auto splitAgain = evaluatePlanetSkyAstronomy(reference, {deepEpoch + 32.0, -31.99});
    const auto nextFrame = evaluatePlanetSkyAstronomy(reference, {deepEpoch, 0.01 + 1.0 / 60.0});
    const auto firstDirection = normalizeVector(sameInstant.moon.earthCenteredPositionMeters);
    const auto equivalentDirection = normalizeVector(splitAgain.moon.earthCenteredPositionMeters);
    const auto laterDirection = normalizeVector(nextFrame.moon.earthCenteredPositionMeters);
    const bool precision = computeVectorLength(subtractVectors(firstDirection, equivalentDirection)) < 1.0e-11 &&
                           computeVectorLength(subtractVectors(firstDirection, laterDirection)) > 1.0e-7;
    const bool orientation =
        std::abs(computeDotProduct(young.moon.northDirectionUnit, young.moon.primeMeridianDirectionUnit)) < 1.0e-12 &&
        computeDotProduct(towardMoon, young.moon.primeMeridianDirectionUnit) < -0.99;

    // Reference from equal-area pinhole-ray sampling with R/d = 0.08629 and phase angle 45 degrees.
    constexpr double youngSineAngularRadius = 0.08629;
    const double gibbousFraction = computeIlluminatedLunarDiscFraction(std::sqrt(0.5), youngSineAngularRadius);
    const double crescentFraction = computeIlluminatedLunarDiscFraction(-std::sqrt(0.5), youngSineAngularRadius);
    const bool projection = std::abs(gibbousFraction - 0.8804) < 0.00015 &&
                            std::abs(crescentFraction - 0.1196) < 0.00015 &&
                            computeIlluminatedLunarDiscFraction(0.0, youngSineAngularRadius) == 0.5 &&
                            computeIlluminatedLunarDiscFraction(0.99, 0.2) == 1.0;
    const bool passed = parallax && periods && phases && precision && orientation && projection;
    int failureCount = 0;
    char details[384];
    std::snprintf(details, sizeof(details),
                  "[lunar-astronomy] %s | young diameter %.2f degrees, modern %.3f, parallax %.2f degrees, "
                  "young orbit %.2f hours, modern %.3f days, phases=%d precision=%d orientation=%d perspective=%d",
                  passed ? "PASS" : "FAIL", youngDiameter, modernDiameter,
                  topocentricParallaxRadians * radiansToDiameterDegrees / 2.0,
                  young.moon.siderealPeriodSeconds / 3600.0,
                  modern.moon.siderealPeriodSeconds / chronology::secondsPerJulianDay, phases, precision, orientation,
                  projection);
    requireSimulationCondition(failureCount, passed, details);
    return failureCount + runEclipseAstronomyTests();
}

} // namespace derivean::simulation::test
