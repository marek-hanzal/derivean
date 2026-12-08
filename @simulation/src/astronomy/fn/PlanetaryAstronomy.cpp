// Planetary astronomy maps split-clock epochs and intervals to the solar calendar, sky, Coriolis and GPU heating (483 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/fn/TidalSpin.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::astronomy {

namespace {

constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kQuarterDaySeconds = 21600.0;
constexpr double kFullDaySeconds = 86400.0;
constexpr double kCanonicalJulianMonthSeconds = 2629800.0; // Exact 1/12 of a 365.25-day Julian year (30.4375 d)
constexpr double kCanonicalJulianYearSeconds = 12.0 * kCanonicalJulianMonthSeconds; // Exact 365.25-day Julian year
constexpr double kCanonicalCenturySeconds = 100.0 * kCanonicalJulianYearSeconds; // Exact 100-year geological quantum
constexpr double kCanonicalMillenniumSeconds = 1000.0 * kCanonicalJulianYearSeconds; // Exact 1,000-year deep-time quantum
constexpr double kDeepGeologicalEpochStartSeconds = 10000.0 * kCanonicalJulianYearSeconds; // Transition from 100 y -> 1 ky quantum
constexpr double kMinimumEpochTransitionGuardSeconds = 1.0e-9; // 1 ns << 1/60 s live micro-step
constexpr double kClockResolutionToleranceMultiplier = 1024.0;
constexpr double kStepAccumulationEpsilonMultiplier = 2048.0; // Bounded ~1024-frame FP64 accumulation (Higham 2002)

double computeRightAscensionReduction(
    double sineOrbitalLongitude,
    double cosineOrbitalLongitude,
    double axialObliquityRadians
) noexcept {
    const double cosineObliquity = std::cos(axialObliquityRadians);
    return std::atan2(
        (cosineObliquity - 1.0) * sineOrbitalLongitude * cosineOrbitalLongitude,
        cosineOrbitalLongitude * cosineOrbitalLongitude + cosineObliquity * sineOrbitalLongitude * sineOrbitalLongitude
    );
}

} // namespace

PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock
) noexcept {
    PlanetaryAstronomyState state{};
    const time::SimulationClock clampedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    const DoubleDoubleValue zero = makeDoubleDouble(0.0);
    const DoubleDoubleValue elapsedSecondsDoubleDouble =
        maxDoubleDouble(makeDoubleDoubleFromSum(clampedClock.epochSeconds, clampedClock.localSeconds), zero);
    const DoubleDoubleValue initialEpochAgeDoubleDouble =
        makeDoubleDouble(std::max(0.0, configuration.initialEpochAgeSeconds));
    const DoubleDoubleValue geologicalAgeDoubleDouble =
        addDoubleDouble(initialEpochAgeDoubleDouble, elapsedSecondsDoubleDouble);
    state.geologicalAgeSeconds = toDoubleValue(geologicalAgeDoubleDouble);

    // Gough (1981) continuous main-sequence solar luminosity evolution: S(t) = S_now / (1 + 0.4 * (1 - t / t_sun)).
    const double normalizedSolarAge =
        state.geologicalAgeSeconds / std::max(configuration.solarMainSequenceAgeSeconds, 1.0);
    const double goughFactor = std::max(0.1, 1.0 + 0.4 * (1.0 - normalizedSolarAge));
    state.solarConstantWattsPerSquareMeter =
        configuration.enableSolarInsolation
            ? (configuration.presentSolarConstantWattsPerSquareMeter / goughFactor)
            : 0.0;

    // Unified 106-bit double-word tidal spin & orbital phase evaluation (#132):
    // Combining (epochSeconds, localSeconds) via exact Knuth TwoSum makes wrapped spin phase,
    // orbital longitude, subsolar west angle, and Sun direction strictly invariant to how a
    // physical instant is split across epochSeconds and localSeconds (zero rollover jump at 4.5 Gyr)
    // while preserving full sub-tick accuracy for both positive and negative local residuals.
    DoubleDoubleValue integratedSpinAngleDoubleDouble = zero;
    evaluateTidalSpinAndPhase(
        configuration,
        initialEpochAgeDoubleDouble,
        elapsedSecondsDoubleDouble,
        state.earthMoonDistanceMeters,
        state.spinAngularVelocityRadiansPerSecond,
        integratedSpinAngleDoubleDouble
    );
    state.integratedSpinAngleRadians = toDoubleValue(integratedSpinAngleDoubleDouble);
    const DoubleDoubleValue wrappedIntegratedSpinAngleDoubleDouble =
        wrapAngleToMinusPiPiDoubleDouble(integratedSpinAngleDoubleDouble);
    state.wrappedIntegratedSpinAngleRadians =
        convertWrappedAngleToMinusPiPiDouble(wrappedIntegratedSpinAngleDoubleDouble);

    const double clampedOrbitalPeriodSeconds = std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double orbitalAngularRate = kTwoPi / clampedOrbitalPeriodSeconds;
    state.siderealDaySeconds = kTwoPi / std::max(state.spinAngularVelocityRadiansPerSecond, 1.0e-12);
    const double synodicAngularSpeedRadiansPerSecond =
        std::max(std::abs(state.spinAngularVelocityRadiansPerSecond - orbitalAngularRate), 1.0e-12);
    state.solarDaySeconds = kTwoPi / synodicAngularSpeedRadiansPerSecond;

    const DoubleDoubleValue orbitRevolutionsDoubleDouble =
        divideDoubleDouble(elapsedSecondsDoubleDouble, makeDoubleDouble(clampedOrbitalPeriodSeconds));
    // The mean Sun advances with the uniform orbit (USNO, The Equation of Time).
    // Both angles are relative to the start, preserving calendar noon at elapsed time zero.
    state.elapsedMeanSolarDays = subtractDoubleDouble(
        divideDoubleDouble(integratedSpinAngleDoubleDouble, kTwoPiDoubleDouble), orbitRevolutionsDoubleDouble
    );

    const DoubleDoubleValue initialOrbitalLongitudeDoubleDouble =
        makeDoubleDouble(configuration.initialOrbitalLongitudeRadians);
    const DoubleDoubleValue orbitalLongitudeDoubleDouble = addDoubleDouble(
        initialOrbitalLongitudeDoubleDouble,
        multiplyDoubleDouble(kTwoPiDoubleDouble, orbitRevolutionsDoubleDouble)
    );
    state.orbitalLongitudeRadians = toDoubleValue(orbitalLongitudeDoubleDouble);
    const DoubleDoubleValue wrappedOrbitalLongitudeDoubleDouble = wrapAngleToMinusPiPiDoubleDouble(
        addDoubleDouble(
            initialOrbitalLongitudeDoubleDouble,
            wrapRevolutionsToMinusPiPiDoubleDouble(orbitRevolutionsDoubleDouble)
        )
    );
    state.wrappedOrbitalLongitudeRadians =
        convertWrappedAngleToMinusPiPiDouble(wrappedOrbitalLongitudeDoubleDouble);

    const double sineObliquity = std::sin(configuration.axialObliquityRadians);
    const double sineOrbitalLongitude = std::sin(state.wrappedOrbitalLongitudeRadians);
    const double cosineOrbitalLongitude = std::cos(state.wrappedOrbitalLongitudeRadians);
    const double sineDeclination = std::clamp(sineObliquity * sineOrbitalLongitude, -1.0, 1.0);
    const double cosineDeclination = std::sqrt(std::max(0.0, 1.0 - sineDeclination * sineDeclination));
    state.solarDeclinationRadians = std::asin(sineDeclination);

    // USNO solar coordinates: smooth unwrapped equatorial right ascension alpha(lambda) on the tilted circular orbit (#82).
    const double rightAscensionReductionRadians = computeRightAscensionReduction(
        sineOrbitalLongitude, cosineOrbitalLongitude, configuration.axialObliquityRadians
    );
    const double unwrappedRightAscensionRadians = state.orbitalLongitudeRadians + rightAscensionReductionRadians;

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the West.
    state.subsolarWestAngleRadians =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - unwrappedRightAscensionRadians;
    const DoubleDoubleValue wrappedSubsolarWestAngleDoubleDouble = wrapAngleToMinusPiPiDoubleDouble(
        subtractDoubleDouble(
            addDoubleDouble(
                makeDoubleDouble(configuration.initialSpinPhaseRadians), wrappedIntegratedSpinAngleDoubleDouble
            ),
            addDoubleDouble(wrappedOrbitalLongitudeDoubleDouble, makeDoubleDouble(rightAscensionReductionRadians))
        )
    );
    state.wrappedSubsolarWestAngleRadians =
        convertWrappedAngleToMinusPiPiDouble(wrappedSubsolarWestAngleDoubleDouble);
    state.sunDirectionUnit = math::normalizeVector(math::Vector3Double{
        cosineDeclination * std::cos(state.wrappedSubsolarWestAngleRadians),
        sineDeclination,
        cosineDeclination * std::sin(state.wrappedSubsolarWestAngleRadians),
    });
    return state;
}

PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept {
    return evaluatePlanetaryAstronomy(configuration, time::makeSimulationClock(elapsedSimulationSeconds));
}

SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& startElapsedClock,
    double deltaSeconds
) noexcept {
    SolarIntervalArcParameters arcParameters{};
    if (!configuration.enableSolarInsolation || !std::isfinite(deltaSeconds) || deltaSeconds <= 0.0) {
        return arcParameters;
    }

    const time::SimulationClock clampedStartClock = time::clampNonNegativeSimulationClock(startElapsedClock);
    const PlanetaryAstronomyState startState = evaluatePlanetaryAstronomy(configuration, clampedStartClock);
    const PlanetaryAstronomyState midpointState = evaluatePlanetaryAstronomy(
        configuration, time::advanceSimulationClock(clampedStartClock, 0.5 * deltaSeconds)
    );

    // Compute exact 106-bit spin-angle delta over [clampedStartClock, clampedStartClock + deltaSeconds]
    // so solar arc endpoints align seamlessly with evaluatePlanetaryAstronomy across 1-day rollovers at 4.5 Gyr (#80, #132).
    const DoubleDoubleValue zero = makeDoubleDouble(0.0);
    const DoubleDoubleValue startElapsedDoubleDouble =
        maxDoubleDouble(makeDoubleDoubleFromSum(clampedStartClock.epochSeconds, clampedStartClock.localSeconds), zero);
    const DoubleDoubleValue startAgeDoubleDouble = addDoubleDouble(
        makeDoubleDouble(std::max(0.0, configuration.initialEpochAgeSeconds)), startElapsedDoubleDouble
    );
    double ignoredDistanceMeters = 0.0;
    double ignoredSpinRateRadiansPerSecond = 0.0;
    DoubleDoubleValue spinAngleDeltaDoubleDouble = zero;
    evaluateTidalSpinAndPhase(
        configuration,
        startAgeDoubleDouble,
        makeDoubleDouble(deltaSeconds),
        ignoredDistanceMeters,
        ignoredSpinRateRadiansPerSecond,
        spinAngleDeltaDoubleDouble
    );

    const double clampedOrbitalPeriodSeconds = std::max(configuration.orbitalPeriodSeconds, 1.0);
    const DoubleDoubleValue deltaOrbitRevolutionsDoubleDouble =
        divideDoubleDouble(makeDoubleDouble(deltaSeconds), makeDoubleDouble(clampedOrbitalPeriodSeconds));
    const DoubleDoubleValue deltaOrbitalLongitudeDoubleDouble =
        multiplyDoubleDouble(kTwoPiDoubleDouble, deltaOrbitRevolutionsDoubleDouble);
    const double startWrappedOrbitalLongitudeRadians = startState.wrappedOrbitalLongitudeRadians;
    const double deltaOrbitalLongitudeRadians = toDoubleValue(deltaOrbitalLongitudeDoubleDouble);
    const double endWrappedOrbitalLongitudeRadians = convertWrappedAngleToMinusPiPiDouble(
        wrapAngleToMinusPiPiDoubleDouble(addDoubleDouble(
            makeDoubleDouble(startWrappedOrbitalLongitudeRadians),
            wrapRevolutionsToMinusPiPiDoubleDouble(deltaOrbitRevolutionsDoubleDouble)
        ))
    );
    const double startRightAscensionReductionRadians = computeRightAscensionReduction(
        std::sin(startWrappedOrbitalLongitudeRadians),
        std::cos(startWrappedOrbitalLongitudeRadians),
        configuration.axialObliquityRadians
    );
    const double endRightAscensionReductionRadians = computeRightAscensionReduction(
        std::sin(endWrappedOrbitalLongitudeRadians),
        std::cos(endWrappedOrbitalLongitudeRadians),
        configuration.axialObliquityRadians
    );
    const DoubleDoubleValue deltaRightAscensionDoubleDouble = addDoubleDouble(
        deltaOrbitalLongitudeDoubleDouble,
        makeDoubleDoubleFromSum(endRightAscensionReductionRadians, -startRightAscensionReductionRadians)
    );
    const DoubleDoubleValue signedDeltaHourAngle =
        subtractDoubleDouble(spinAngleDeltaDoubleDouble, deltaRightAscensionDoubleDouble);
    const DoubleDoubleValue hourAngleTravel = compareDoubleDouble(signedDeltaHourAngle, zero) < 0
        ? negateDoubleDouble(signedDeltaHourAngle)
        : signedDeltaHourAngle;

    double fullSolarDayCount =
        std::floor(toDoubleValue(divideDoubleDouble(hourAngleTravel, kTwoPiDoubleDouble)));
    DoubleDoubleValue remainderDeltaHourAngleDoubleDouble = subtractDoubleDouble(
        hourAngleTravel,
        multiplyDoubleDouble(makeDoubleDouble(fullSolarDayCount), kTwoPiDoubleDouble)
    );
    if (remainderDeltaHourAngleDoubleDouble.highPart < 0.0 && fullSolarDayCount > 0.0) {
        fullSolarDayCount -= 1.0;
        remainderDeltaHourAngleDoubleDouble =
            addDoubleDouble(remainderDeltaHourAngleDoubleDouble, kTwoPiDoubleDouble);
    } else if (toDoubleValue(remainderDeltaHourAngleDoubleDouble) >= kTwoPi) {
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

SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept {
    return computeSolarIntervalArcParameters(
        configuration, time::makeSimulationClock(startElapsedSeconds), deltaSeconds
    );
}

double computeEpochTransitionToleranceSeconds(
    const time::SimulationClock& elapsedSimulationClock,
    double epochBoundarySeconds
) noexcept {
    constexpr double kDoubleEpsilon = std::numeric_limits<double>::epsilon();
    const double clockResolutionBoundSeconds =
        kClockResolutionToleranceMultiplier * time::computeSimulationClockResolutionSeconds(elapsedSimulationClock);
    const double boundaryResidualBoundSeconds = std::isfinite(epochBoundarySeconds)
        ? (kClockResolutionToleranceMultiplier * std::abs(epochBoundarySeconds) * (kDoubleEpsilon * kDoubleEpsilon))
        : 0.0;
    return std::max({
        clockResolutionBoundSeconds,
        boundaryResidualBoundSeconds,
        kMinimumEpochTransitionGuardSeconds,
    });
}

double computeStepAlignmentToleranceSeconds(
    const time::SimulationClock& elapsedSimulationClock,
    double referenceDurationSeconds
) noexcept {
    constexpr double kDoubleEpsilon = std::numeric_limits<double>::epsilon();
    const double epochTransitionToleranceSeconds =
        computeEpochTransitionToleranceSeconds(elapsedSimulationClock, referenceDurationSeconds);
    const double durationAccumulationBoundSeconds = std::isfinite(referenceDurationSeconds)
        ? (kStepAccumulationEpsilonMultiplier * std::abs(referenceDurationSeconds) * kDoubleEpsilon)
        : 0.0;
    return std::max(epochTransitionToleranceSeconds, durationAccumulationBoundSeconds);
}

bool isGeologicalWarpDurationSeconds(
    double durationSeconds
) noexcept {
    const double centuryAlignmentToleranceSeconds =
        computeStepAlignmentToleranceSeconds(time::SimulationClock{}, kCanonicalCenturySeconds);
    return std::isfinite(durationSeconds) &&
           durationSeconds >= kCanonicalCenturySeconds - centuryAlignmentToleranceSeconds;
}

double computeCanonicalGeologicalEpochQuantumSeconds(
    const time::SimulationClock& elapsedSimulationClock
) noexcept {
    const time::SimulationClock clampedElapsedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    const double centuryBoundaryToleranceSeconds =
        computeEpochTransitionToleranceSeconds(clampedElapsedClock, kCanonicalCenturySeconds);
    const double distanceToCenturyEpochSeconds = time::computeSimulationClockDifferenceSeconds(
        time::makeSimulationClock(kCanonicalCenturySeconds), clampedElapsedClock
    );
    if (distanceToCenturyEpochSeconds > centuryBoundaryToleranceSeconds) {
        return std::min(kCanonicalJulianMonthSeconds, distanceToCenturyEpochSeconds);
    }
    const double deepEpochBoundaryToleranceSeconds =
        computeEpochTransitionToleranceSeconds(clampedElapsedClock, kDeepGeologicalEpochStartSeconds);
    const double distanceToDeepEpochSeconds = time::computeSimulationClockDifferenceSeconds(
        time::makeSimulationClock(kDeepGeologicalEpochStartSeconds), clampedElapsedClock
    );
    if (distanceToDeepEpochSeconds > deepEpochBoundaryToleranceSeconds) {
        return std::min(kCanonicalCenturySeconds, distanceToDeepEpochSeconds);
    }
    return kCanonicalMillenniumSeconds;
}

double computeCanonicalGeologicalEpochQuantumSeconds(
    double elapsedSimulationSeconds
) noexcept {
    return computeCanonicalGeologicalEpochQuantumSeconds(time::makeSimulationClock(elapsedSimulationSeconds));
}

double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& /*configuration*/,
    const time::SimulationClock& elapsedSimulationClock,
    double remainingSeconds
) noexcept {
    if (!std::isfinite(remainingSeconds) || remainingSeconds <= 0.0) {
        return 0.0;
    }
    const double monthToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalJulianMonthSeconds);
    if (remainingSeconds < kCanonicalJulianMonthSeconds - monthToleranceSeconds) {
        const double fullDayToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kFullDaySeconds);
        if (remainingSeconds > kFullDaySeconds + fullDayToleranceSeconds) {
            return kFullDaySeconds;
        }
        const double quarterDayToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kQuarterDaySeconds);
        if (remainingSeconds > kQuarterDaySeconds + quarterDayToleranceSeconds) {
            return kQuarterDaySeconds;
        }
        return remainingSeconds;
    }

    const double geologicalEpochQuantumSeconds =
        computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock);
    const double geologicalQuantumToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, geologicalEpochQuantumSeconds);
    if (remainingSeconds >= geologicalEpochQuantumSeconds - geologicalQuantumToleranceSeconds) {
        return std::min(remainingSeconds, geologicalEpochQuantumSeconds);
    }
    const double centuryToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalCenturySeconds);
    if (remainingSeconds >= kCanonicalCenturySeconds - centuryToleranceSeconds) {
        return std::min(remainingSeconds, kCanonicalCenturySeconds);
    }
    return std::min(remainingSeconds, kCanonicalJulianMonthSeconds);
}

double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double remainingSeconds
) noexcept {
    return computeCanonicalMacroStepQuantumSeconds(
        configuration, time::makeSimulationClock(elapsedSimulationSeconds), remainingSeconds
    );
}

double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock,
    double warpRateSecondsPerRealSecond
) noexcept {
    if (!std::isfinite(warpRateSecondsPerRealSecond) || warpRateSecondsPerRealSecond <= 0.0) {
        return 0.0;
    }
    // Geological deep-time warp tier (100y/s, 1ky/s, 100ky/s, 1My/s): ONE rate-independent epoch-aligned
    // schedule so display speed only paces time accumulation and never alters the physical step sequence.
    const double centuryToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalCenturySeconds);
    if (warpRateSecondsPerRealSecond >= kCanonicalCenturySeconds - centuryToleranceSeconds) {
        return computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock);
    }
    // Seasonal orbital warp tier (1mo/s, 1y/s, 10y/s): shared exact 1/12 Julian year seasonal quantum.
    const double monthToleranceSeconds =
        computeStepAlignmentToleranceSeconds(elapsedSimulationClock, kCanonicalJulianMonthSeconds);
    if (warpRateSecondsPerRealSecond >= kCanonicalJulianMonthSeconds - monthToleranceSeconds) {
        return kCanonicalJulianMonthSeconds;
    }
    // Diurnal orbital warp tier (e.g. 1d/s): diurnal-resolved sub-day quantum.
    return computeCanonicalMacroStepQuantumSeconds(
        configuration, time::SimulationClock{}, warpRateSecondsPerRealSecond
    );
}

double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double warpRateSecondsPerRealSecond
) noexcept {
    return computeCanonicalContinuousWarpQuantumSeconds(
        configuration, time::makeSimulationClock(elapsedSimulationSeconds), warpRateSecondsPerRealSecond
    );
}

double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept {
    const double minimumPendingToleranceSeconds =
        computeEpochTransitionToleranceSeconds(elapsedSimulationClock, 0.0);
    if (!std::isfinite(pendingWarpSeconds) || pendingWarpSeconds <= minimumPendingToleranceSeconds) {
        return 0.0;
    }
    // Geological-tier pending requests (+100y..+1My, boundary-clamped remainders, or active geological
    // continuous warp >= 100y/s) take precedence over any lower-tier stored warp rate (e.g. seasonal
    // 1 y/s retained while paused) so discrete geological jumps never degrade to seasonal/diurnal steps (#97).
    if (isPendingWarpGeological) {
        const double geologicalEpochQuantumSeconds =
            computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationClock);
        const double quantumSnapToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, geologicalEpochQuantumSeconds);
        if (geologicalEpochQuantumSeconds <= 0.0 ||
            pendingWarpSeconds < geologicalEpochQuantumSeconds - quantumSnapToleranceSeconds) {
            return 0.0;
        }
        return geologicalEpochQuantumSeconds;
    }
    if (std::isfinite(warpRateSecondsPerRealSecond) && warpRateSecondsPerRealSecond > 0.0) {
        const double continuousQuantumSeconds = computeCanonicalContinuousWarpQuantumSeconds(
            configuration, elapsedSimulationClock, warpRateSecondsPerRealSecond
        );
        const double quantumSnapToleranceSeconds =
            computeStepAlignmentToleranceSeconds(elapsedSimulationClock, continuousQuantumSeconds);
        if (continuousQuantumSeconds <= 0.0 ||
            pendingWarpSeconds < continuousQuantumSeconds - quantumSnapToleranceSeconds) {
            return 0.0;
        }
        return continuousQuantumSeconds;
    }
    // Diurnal / seasonal discrete orbital jumps (< 100 y: +1d, +10d, +100d, +1y, +10y).
    return computeCanonicalMacroStepQuantumSeconds(
        configuration, elapsedSimulationClock, pendingWarpSeconds
    );
}

double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept {
    return computeCanonicalOrbitalWarpStepQuantumSeconds(
        configuration,
        time::makeSimulationClock(elapsedSimulationSeconds),
        pendingWarpSeconds,
        warpRateSecondsPerRealSecond,
        isPendingWarpGeological
    );
}

} // namespace derivean::simulation::astronomy
