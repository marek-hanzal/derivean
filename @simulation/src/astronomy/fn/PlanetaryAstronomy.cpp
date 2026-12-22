#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "time/schema/SimulationClock.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/SolarSystemEphemeris.hpp"
#include "astronomy/fn/TidalSpin.hpp"
#include "astronomy/solar/constant/OrbitalRevolutionRadians.hpp"
#include "astronomy/solar/fn/ComputeRightAscensionReduction.hpp"
#include "astronomy/solar/fn/EvaluateGoughSolarConstant.hpp"
#include "lunar-orbit/fn/EvaluateLunarOrbit.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-corona/fn/EvaluateSolarCorona.hpp"
#include "solar-orbit/fn/EarthSolarOrbit.hpp"
#include "solar-orbit/fn/SolarOrbitGeometry.hpp"
#include "tidal-orbit/schema/LunarTidalTrajectory.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::astronomy {

namespace {

PlanetaryAstronomyState evaluatePlanetaryGeometry(const PlanetaryOrbitConfiguration& configuration,
                                                  const time::SimulationClock& elapsedSimulationClock,
                                                  LunarTidalTrajectory* lunarTrajectory) noexcept {
    PlanetaryAstronomyState state{};
    const time::SimulationClock clampedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    const DoubleDoubleValue zero = makeDoubleDouble(0.0);
    const DoubleDoubleValue elapsedSecondsDoubleDouble =
        maximumDoubleDouble(makeDoubleDoubleFromSum(clampedClock.epochSeconds, clampedClock.localSeconds), zero);
    const DoubleDoubleValue initialEpochAgeDoubleDouble =
        makeDoubleDouble(std::max(0.0, configuration.initialEpochAgeSeconds));
    const DoubleDoubleValue geologicalAgeDoubleDouble =
        addDoubleDouble(initialEpochAgeDoubleDouble, elapsedSecondsDoubleDouble);
    state.geologicalAgeSeconds = toDoubleValue(geologicalAgeDoubleDouble);

    // Gough (1981) continuous main-sequence solar luminosity evolution with unified normalized-age clamp [0.0, 1.5].
    state.referenceSolarIrradianceWattsPerSquareMeter =
        configuration.enableSolarInsolation
            ? evaluateGoughSolarConstantWattsPerSquareMeter(configuration.presentSolarConstantWattsPerSquareMeter,
                                                            state.geologicalAgeSeconds,
                                                            configuration.solarMainSequenceAgeSeconds)
            : 0.0;

    // Unified 106-bit double-word tidal spin & orbital phase evaluation (#132):
    // Combining (epochSeconds, localSeconds) via exact Knuth TwoSum makes wrapped spin phase,
    // orbital longitude, subsolar west angle, and Sun direction strictly invariant to how a
    // physical instant is split across epochSeconds and localSeconds (zero rollover jump at 4.5 Gyr)
    // while preserving full sub-tick accuracy for both positive and negative local residuals.
    DoubleDoubleValue integratedSpinAngleDoubleDouble = zero;
    evaluateTidalSpinAndPhase(configuration, initialEpochAgeDoubleDouble, elapsedSecondsDoubleDouble,
                              state.earthMoonDistanceMeters, state.spinAngularVelocityRadiansPerSecond,
                              integratedSpinAngleDoubleDouble, lunarTrajectory);
    state.integratedSpinAngleRadians = toDoubleValue(integratedSpinAngleDoubleDouble);
    const DoubleDoubleValue wrappedIntegratedSpinAngleDoubleDouble =
        wrapAngleToMinusPiPiDoubleDouble(integratedSpinAngleDoubleDouble);
    state.wrappedIntegratedSpinAngleRadians =
        convertWrappedAngleToMinusPiPiDouble(wrappedIntegratedSpinAngleDoubleDouble);
    const auto wrappedSpinPhase = wrapAngleToMinusPiPiDoubleDouble(addDoubleDouble(
        makeDoubleDouble(configuration.initialSpinPhaseRadians), wrappedIntegratedSpinAngleDoubleDouble));
    state.wrappedSpinPhaseRadians = convertWrappedAngleToMinusPiPiDouble(wrappedSpinPhase);

    const double clampedOrbitalPeriodSeconds = std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double orbitalAngularRate = orbitalRevolutionRadians / clampedOrbitalPeriodSeconds;
    state.siderealDaySeconds = orbitalRevolutionRadians / std::max(state.spinAngularVelocityRadiansPerSecond, 1.0e-12);
    const double synodicAngularSpeedRadiansPerSecond =
        std::max(std::abs(state.spinAngularVelocityRadiansPerSecond - orbitalAngularRate), 1.0e-12);
    state.solarDaySeconds = orbitalRevolutionRadians / synodicAngularSpeedRadiansPerSecond;

    const DoubleDoubleValue orbitRevolutionsDoubleDouble =
        divideDoubleDouble(elapsedSecondsDoubleDouble, makeDoubleDouble(clampedOrbitalPeriodSeconds));
    // The mean Sun advances with the uniform orbit (USNO, The Equation of Time).
    const auto meanSolarOriginRevolutions = divideDoubleDouble(
        makeDoubleDouble(configuration.initialSpinPhaseRadians - configuration.initialMeanSolarLongitudeRadians),
        kTwoPiDoubleDouble);
    state.elapsedMeanSolarDays =
        addDoubleDouble(meanSolarOriginRevolutions,
                        subtractDoubleDouble(divideDoubleDouble(integratedSpinAngleDoubleDouble, kTwoPiDoubleDouble),
                                             orbitRevolutionsDoubleDouble));

    if (configuration.fixedSolarOrbit) {
        state.solarOrbit = *configuration.fixedSolarOrbit;
        state.solarOrbit.source = SolarOrbitElements::Source::Prescribed;
    } else {
        state.solarOrbit = earthSolarOrbit(subtractDoubleDouble(
            geologicalAgeDoubleDouble, makeDoubleDouble(chronology::planetGenerationEnd.epochSeconds)));
    }
    const auto meanOrigin = makeDoubleDouble(configuration.initialMeanSolarLongitudeRadians);
    const auto wrappedMean = wrapAngleToMinusPiPiDoubleDouble(
        addDoubleDouble(meanOrigin, wrapRevolutionsToMinusPiPiDoubleDouble(orbitRevolutionsDoubleDouble)));
    double distanceInSemimajorAxes;
    const auto correction =
        makeDoubleDouble(solarEquationOfCenter(toDoubleValue(wrappedMean), state.solarOrbit, distanceInSemimajorAxes));
    state.sunDistanceMeters = astronomicalUnitMeters * distanceInSemimajorAxes;
    const auto wrappedOrbitalLongitudeDoubleDouble =
        wrapAngleToMinusPiPiDoubleDouble(addDoubleDouble(wrappedMean, correction));
    state.wrappedOrbitalLongitudeRadians = convertWrappedAngleToMinusPiPiDouble(wrappedOrbitalLongitudeDoubleDouble);
    state.orbitalLongitudeRadians = toDoubleValue(addDoubleDouble(
        addDoubleDouble(meanOrigin, multiplyDoubleDouble(kTwoPiDoubleDouble, orbitRevolutionsDoubleDouble)),
        correction));

    const double sineObliquity = std::sin(state.solarOrbit.axialObliquityRadians);
    const double sineOrbitalLongitude = std::sin(state.wrappedOrbitalLongitudeRadians);
    const double cosineOrbitalLongitude = std::cos(state.wrappedOrbitalLongitudeRadians);
    const double sineDeclination = std::clamp(sineObliquity * sineOrbitalLongitude, -1.0, 1.0);
    const double cosineDeclination = std::sqrt(std::max(0.0, 1.0 - sineDeclination * sineDeclination));
    state.solarDeclinationRadians = std::asin(sineDeclination);

    // USNO solar coordinates: smooth unwrapped equatorial right ascension alpha(lambda) on the tilted orbit
    // (#82).
    const double rightAscensionReductionRadians = computeRightAscensionReduction(
        sineOrbitalLongitude, cosineOrbitalLongitude, state.solarOrbit.axialObliquityRadians);
    const double unwrappedRightAscensionRadians = state.orbitalLongitudeRadians + rightAscensionReductionRadians;

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the
    // West.
    state.subsolarWestAngleRadians =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - unwrappedRightAscensionRadians;
    const DoubleDoubleValue wrappedSubsolarWestAngleDoubleDouble =
        wrapAngleToMinusPiPiDoubleDouble(subtractDoubleDouble(
            addDoubleDouble(makeDoubleDouble(configuration.initialSpinPhaseRadians),
                            wrappedIntegratedSpinAngleDoubleDouble),
            addDoubleDouble(wrappedOrbitalLongitudeDoubleDouble, makeDoubleDouble(rightAscensionReductionRadians))));
    state.wrappedSubsolarWestAngleRadians = convertWrappedAngleToMinusPiPiDouble(wrappedSubsolarWestAngleDoubleDouble);
    state.sunDirectionUnit = math::normalizeVector(math::Vector3Double{
        cosineDeclination * std::cos(state.wrappedSubsolarWestAngleRadians),
        sineDeclination,
        cosineDeclination * std::sin(state.wrappedSubsolarWestAngleRadians),
    });
    return state;
}

} // namespace

PlanetaryAstronomyState evaluatePlanetaryAstronomy(const PlanetaryOrbitConfiguration& configuration,
                                                   const time::SimulationClock& elapsedSimulationClock) noexcept {
    return evaluatePlanetaryGeometry(configuration, elapsedSimulationClock, nullptr);
}

PlanetSkyAstronomyState evaluatePlanetSkyAstronomy(const PlanetaryOrbitConfiguration& configuration,
                                                   const time::SimulationClock& elapsedSimulationClock) noexcept {
    LunarTidalTrajectory trajectory{};
    const auto planet = evaluatePlanetaryGeometry(configuration, elapsedSimulationClock, &trajectory);
    return {
        .planet = planet,
        .moon = evaluateLunarOrbit(trajectory, planet.earthMoonDistanceMeters, planet.solarOrbit.axialObliquityRadians,
                                   planet.wrappedSpinPhaseRadians),
        .earthCenteredSunPositionMeters = math::scaleVector(planet.sunDirectionUnit, planet.sunDistanceMeters),
        .solarCorona = evaluateSolarCorona(elapsedSimulationClock, planet.wrappedSpinPhaseRadians,
                                           SolarCoronaDensityModel::PredictiveScienceEclipse2020,
                                           configuration.initialEpochAgeSeconds),
        .solarSystem = evaluateSolarSystemEphemeris(configuration, elapsedSimulationClock, planet),
    };
}

PlanetaryAstronomyState evaluatePlanetaryAstronomy(const PlanetaryOrbitConfiguration& configuration,
                                                   double elapsedSimulationSeconds) noexcept {
    return evaluatePlanetaryAstronomy(configuration, time::makeSimulationClock(elapsedSimulationSeconds));
}

} // namespace derivean::simulation::astronomy
