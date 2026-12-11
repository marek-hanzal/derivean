#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "astronomy/type/SolarIntervalArcParameters.hpp"
#include "time/type/SimulationClock.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/TidalSpin.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "astronomy/solar/fn/ComputeRightAscensionReduction.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

SolarIntervalArcParameters computeSolarIntervalArcParameters(const PlanetaryOrbitConfiguration& configuration,
                                                             const time::SimulationClock& startElapsedClock,
                                                             double deltaSeconds) noexcept {
    SolarIntervalArcParameters arcParameters{};
    if (!configuration.enableSolarInsolation || !std::isfinite(deltaSeconds) || deltaSeconds <= 0.0) {
        return arcParameters;
    }

    const time::SimulationClock clampedStartClock = time::clampNonNegativeSimulationClock(startElapsedClock);
    const PlanetaryAstronomyState startState = evaluatePlanetaryAstronomy(configuration, clampedStartClock);
    const PlanetaryAstronomyState midpointState =
        evaluatePlanetaryAstronomy(configuration, time::advanceSimulationClock(clampedStartClock, 0.5 * deltaSeconds));

    // Compute exact 106-bit spin-angle delta over [clampedStartClock, clampedStartClock + deltaSeconds]
    // so solar arc endpoints align seamlessly with evaluatePlanetaryAstronomy across 1-day rollovers at 4.5 Gyr (#80,
    // #132).
    const DoubleDoubleValue zero = makeDoubleDouble(0.0);
    const DoubleDoubleValue startElapsedDoubleDouble = maximumDoubleDouble(
        makeDoubleDoubleFromSum(clampedStartClock.epochSeconds, clampedStartClock.localSeconds), zero);
    const DoubleDoubleValue startAgeDoubleDouble = addDoubleDouble(
        makeDoubleDouble(std::max(0.0, configuration.initialEpochAgeSeconds)), startElapsedDoubleDouble);
    double ignoredDistanceMeters = 0.0;
    double ignoredSpinRateRadiansPerSecond = 0.0;
    DoubleDoubleValue spinAngleDeltaDoubleDouble = zero;
    evaluateTidalSpinAndPhase(configuration, startAgeDoubleDouble, makeDoubleDouble(deltaSeconds),
                              ignoredDistanceMeters, ignoredSpinRateRadiansPerSecond, spinAngleDeltaDoubleDouble);

    const double clampedOrbitalPeriodSeconds = std::max(configuration.orbitalPeriodSeconds, 1.0);
    const DoubleDoubleValue deltaOrbitRevolutionsDoubleDouble =
        divideDoubleDouble(makeDoubleDouble(deltaSeconds), makeDoubleDouble(clampedOrbitalPeriodSeconds));
    const DoubleDoubleValue deltaOrbitalLongitudeDoubleDouble =
        multiplyDoubleDouble(kTwoPiDoubleDouble, deltaOrbitRevolutionsDoubleDouble);
    const double startWrappedOrbitalLongitudeRadians = startState.wrappedOrbitalLongitudeRadians;
    const double deltaOrbitalLongitudeRadians = toDoubleValue(deltaOrbitalLongitudeDoubleDouble);
    const double endWrappedOrbitalLongitudeRadians =
        convertWrappedAngleToMinusPiPiDouble(wrapAngleToMinusPiPiDoubleDouble(
            addDoubleDouble(makeDoubleDouble(startWrappedOrbitalLongitudeRadians),
                            wrapRevolutionsToMinusPiPiDoubleDouble(deltaOrbitRevolutionsDoubleDouble))));
    const double startRightAscensionReductionRadians = computeRightAscensionReduction(
        std::sin(startWrappedOrbitalLongitudeRadians), std::cos(startWrappedOrbitalLongitudeRadians),
        configuration.axialObliquityRadians);
    const double endRightAscensionReductionRadians = computeRightAscensionReduction(
        std::sin(endWrappedOrbitalLongitudeRadians), std::cos(endWrappedOrbitalLongitudeRadians),
        configuration.axialObliquityRadians);
    const DoubleDoubleValue deltaRightAscensionDoubleDouble = addDoubleDouble(
        deltaOrbitalLongitudeDoubleDouble,
        makeDoubleDoubleFromSum(endRightAscensionReductionRadians, -startRightAscensionReductionRadians));
    const DoubleDoubleValue signedDeltaHourAngle =
        subtractDoubleDouble(spinAngleDeltaDoubleDouble, deltaRightAscensionDoubleDouble);
    const DoubleDoubleValue hourAngleTravel = compareDoubleDouble(signedDeltaHourAngle, zero) < 0
                                                  ? negateDoubleDouble(signedDeltaHourAngle)
                                                  : signedDeltaHourAngle;

    double fullSolarDayCount = std::floor(toDoubleValue(divideDoubleDouble(hourAngleTravel, kTwoPiDoubleDouble)));
    DoubleDoubleValue remainderDeltaHourAngleDoubleDouble = subtractDoubleDouble(
        hourAngleTravel, multiplyDoubleDouble(makeDoubleDouble(fullSolarDayCount), kTwoPiDoubleDouble));
    if (remainderDeltaHourAngleDoubleDouble.highPart < 0.0 && fullSolarDayCount > 0.0) {
        fullSolarDayCount -= 1.0;
        remainderDeltaHourAngleDoubleDouble = addDoubleDouble(remainderDeltaHourAngleDoubleDouble, kTwoPiDoubleDouble);
    } else if (toDoubleValue(remainderDeltaHourAngleDoubleDouble) >= orbitalRevolutionRadians) {
        fullSolarDayCount += 1.0;
        remainderDeltaHourAngleDoubleDouble =
            subtractDoubleDouble(remainderDeltaHourAngleDoubleDouble, kTwoPiDoubleDouble);
    }
    const double remainderDeltaHourAngleRadians = std::max(0.0, toDoubleValue(remainderDeltaHourAngleDoubleDouble));

    arcParameters.solarConstantWattsPerSquareMeter = midpointState.solarConstantWattsPerSquareMeter;
    arcParameters.midpointDeclinationRadians = midpointState.solarDeclinationRadians;
    arcParameters.startOrbitalLongitudeRadians = startWrappedOrbitalLongitudeRadians;
    arcParameters.deltaOrbitalLongitudeRadians = deltaOrbitalLongitudeRadians;
    arcParameters.sineAxialObliquity = std::sin(configuration.axialObliquityRadians);
    arcParameters.startSubsolarWestRadians = startState.wrappedSubsolarWestAngleRadians;
    arcParameters.fullSolarDayCount = fullSolarDayCount;
    arcParameters.remainderDeltaHourAngleRadians = remainderDeltaHourAngleRadians;
    arcParameters.totalDeltaHourAngleRadians = toDoubleValue(signedDeltaHourAngle);
    return arcParameters;
}

SolarIntervalArcParameters computeSolarIntervalArcParameters(const PlanetaryOrbitConfiguration& configuration,
                                                             double startElapsedSeconds, double deltaSeconds) noexcept {
    return computeSolarIntervalArcParameters(configuration, time::makeSimulationClock(startElapsedSeconds),
                                             deltaSeconds);
}

} // namespace derivean::simulation::astronomy
