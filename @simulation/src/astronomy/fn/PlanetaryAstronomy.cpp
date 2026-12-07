// Cohesive planetary astronomy kinematics module: Gough (1981) Faint Young Sun, Darwin/Goldreich-Soter tidal spin-down, USNO right ascension, 106-bit double-word split-clock phase evaluation, clock-derived epoch/step tolerances, and GPU arc parameters (742 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::astronomy {

namespace {

constexpr double kGravitationalConstantCubicMetersPerKilogramSecondSquared = 6.67430e-11;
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
constexpr double kTidalIntegralDoubleDoubleTaylorThreshold = 1.0e-2;
constexpr int kTidalIntegralDoubleDoubleTaylorTermCount = 16;
constexpr double kMinimumNormalizedDistancePower = 1.0e-12;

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

// Evaluates Earth-Moon tidal spin state and exact closed-form 106-bit double-word integrated rotation phase over
// [startAgeSeconds, max(0, startAgeSeconds + signedDurationSeconds)] (Dekker 1971; Knuth 1997; Joldes, Muller &
// Popescu 2017). Darwin (1879) / Goldreich & Soter (1966) recession ODE da/dt = kappa * a^(-11/2) integrates
// analytically to a(tau) = a_now * u(tau)^(2/13), and total angular momentum conservation I*Omega + mu*sqrt(G*M*a)
// = const yields Omega(tau) = Omega_now + K_L * (1 - u(tau)^(1/13)) with exact closed-form integral over tau.
// Signed negative intervals integrate directly over the exact signed duration (clamped only if crossing t = 0)
// without ever reconstructing duration via endAge - startAge (#132).
void evaluateTidalSpinAndPhaseDoubleDouble(
    const PlanetaryOrbitConfiguration& configuration,
    const DoubleDoubleValue& startAgeSeconds,
    const DoubleDoubleValue& signedDurationSeconds,
    double& outEarthMoonDistanceMeters,
    double& outSpinAngularVelocityRadiansPerSecond,
    DoubleDoubleValue& outIntegratedSpinAngleRadians
) noexcept {
    const DoubleDoubleValue zero = makeDoubleDouble(0.0);
    const DoubleDoubleValue clampedStartAgeSeconds = maxDoubleDouble(startAgeSeconds, zero);
    const DoubleDoubleValue rawEndAgeSeconds = addDoubleDouble(clampedStartAgeSeconds, signedDurationSeconds);

    DoubleDoubleValue effectiveSignedDurationSeconds = signedDurationSeconds;
    DoubleDoubleValue currentAgeSeconds = rawEndAgeSeconds;
    if (compareDoubleDouble(signedDurationSeconds, zero) < 0 && compareDoubleDouble(rawEndAgeSeconds, zero) < 0) {
        currentAgeSeconds = zero;
        effectiveSignedDurationSeconds = negateDoubleDouble(clampedStartAgeSeconds);
    }

    if (!configuration.enableTidalSpinEvolution) {
        outEarthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters;
        outSpinAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond;
        outIntegratedSpinAngleRadians = multiplyDoubleDouble(
            makeDoubleDouble(outSpinAngularVelocityRadiansPerSecond), effectiveSignedDurationSeconds
        );
        return;
    }

    const DoubleDoubleValue one = makeDoubleDouble(1.0);
    const DoubleDoubleValue minimumDistancePower = makeDoubleDouble(kMinimumNormalizedDistancePower);
    const double clampedPresentDistanceMeters = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const double clampedInitialDistanceMeters =
        std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, clampedPresentDistanceMeters);
    const DoubleDoubleValue presentDistance = makeDoubleDouble(clampedPresentDistanceMeters);
    const DoubleDoubleValue initialDistance = makeDoubleDouble(clampedInitialDistanceMeters);
    const DoubleDoubleValue calibrationHorizon = makeDoubleDouble(std::max(configuration.tidalCalibrationHorizonSeconds, 1.0));

    const DoubleDoubleValue normalizedInitialDistance = divideDoubleDouble(initialDistance, presentDistance);
    const DoubleDoubleValue normalizedDistancePowerZero =
        computeIntegerPowerThirteenDoubleDouble(computeSquareRootDoubleDouble(normalizedInitialDistance));
    const DoubleDoubleValue oneMinusNormalizedDistancePowerZero =
        subtractDoubleDouble(one, normalizedDistancePowerZero);

    const DoubleDoubleValue normalizedDistancePowerStartUnclamped = addDoubleDouble(
        normalizedDistancePowerZero,
        multiplyDoubleDouble(
            oneMinusNormalizedDistancePowerZero, divideDoubleDouble(clampedStartAgeSeconds, calibrationHorizon)
        )
    );
    const DoubleDoubleValue normalizedDistancePowerCurrentUnclamped = addDoubleDouble(
        normalizedDistancePowerZero,
        multiplyDoubleDouble(
            oneMinusNormalizedDistancePowerZero, divideDoubleDouble(currentAgeSeconds, calibrationHorizon)
        )
    );
    const DoubleDoubleValue normalizedDistancePowerStart =
        maxDoubleDouble(normalizedDistancePowerStartUnclamped, minimumDistancePower);
    const DoubleDoubleValue normalizedDistancePowerCurrent =
        maxDoubleDouble(normalizedDistancePowerCurrentUnclamped, minimumDistancePower);

    const DoubleDoubleValue currentThirteenthRoot =
        computeThirteenthRootDoubleDouble(normalizedDistancePowerCurrent);
    const DoubleDoubleValue currentOneMinusThirteenthRoot =
        computeOneMinusThirteenthRootDoubleDouble(normalizedDistancePowerCurrent, currentThirteenthRoot);
    const DoubleDoubleValue earthMoonDistanceDoubleDouble = multiplyDoubleDouble(
        presentDistance, multiplyDoubleDouble(currentThirteenthRoot, currentThirteenthRoot)
    );
    outEarthMoonDistanceMeters = toDoubleValue(earthMoonDistanceDoubleDouble);

    const DoubleDoubleValue totalMass = maxDoubleDouble(
        makeDoubleDoubleFromSum(configuration.earthMassKilograms, configuration.moonMassKilograms), one
    );
    const DoubleDoubleValue reducedMass = divideDoubleDouble(
        makeDoubleDoubleFromProduct(configuration.earthMassKilograms, configuration.moonMassKilograms), totalMass
    );
    const DoubleDoubleValue gravitationalDistanceTerm = multiplyDoubleDouble(
        multiplyDoubleDouble(makeDoubleDouble(kGravitationalConstantCubicMetersPerKilogramSecondSquared), totalMass),
        presentDistance
    );
    const DoubleDoubleValue orbitalAngularMomentumScale = divideDoubleDouble(
        multiplyDoubleDouble(reducedMass, computeSquareRootDoubleDouble(gravitationalDistanceTerm)),
        makeDoubleDouble(std::max(configuration.earthMomentOfInertiaKilogramMetersSquared, 1.0))
    );

    const DoubleDoubleValue presentSpinRate =
        makeDoubleDouble(configuration.presentSiderealAngularVelocityRadiansPerSecond);
    const double lunarMeanMotion = std::sqrt(
        (kGravitationalConstantCubicMetersPerKilogramSecondSquared * toDoubleValue(totalMass)) /
        (outEarthMoonDistanceMeters * outEarthMoonDistanceMeters * outEarthMoonDistanceMeters)
    );
    const DoubleDoubleValue rawSpinRate = addDoubleDouble(
        presentSpinRate, multiplyDoubleDouble(orbitalAngularMomentumScale, currentOneMinusThirteenthRoot)
    );
    outSpinAngularVelocityRadiansPerSecond = std::max(toDoubleValue(rawSpinRate), lunarMeanMotion);

    // Exact closed-form 106-bit tidal spin-excess integral:
    //   J = integral_0^T (1 - u(s)^(1/13)) ds, with r = (1 - u_0) / T_cal and x = (r * T) / u_start.
    // Two well-conditioned double-word regimes partition x at |x| = 1e-2 (continuity < 2e-29):
    //   1. |x| < 1e-2: 16-term double-word binomial Taylor series for M(x) - 1 = sum_{k=1}^{16} C(1/13, k)/(k+1) * x^k
    //      (omitted 17th term < 1e-35 << 2^-106), avoiding cancellation for arbitrary small steps down to sub-nanoseconds.
    //   2. |x| >= 1e-2: exact antiderivative F(u) = u * (1 + 13 * (1 - u^(1/13))) / 14 evaluated in 106-bit double-word
    //      arithmetic, giving J = T_cal * (F(u_end) - F(u_start)) / (1 - u_0) with ~99-106 bits (~30 digits) accuracy
    //      at 4.5 Gyr and zero decomposition drift across SimulationClock rollovers (#132, #139 v3).
    // When u_unclamped(0) < u_floor = kMinimumNormalizedDistancePower, the clamped prefix [0, T_clamped] stays
    // constant at u_floor until unclamp age t_unclamp = T_cal * (u_floor - u_0) / (1 - u_0), and any remaining
    // unclamped suffix starts smoothly at u = u_floor (#139 v3).
    const DoubleDoubleValue startThirteenthRoot =
        computeThirteenthRootDoubleDouble(normalizedDistancePowerStart);
    const DoubleDoubleValue startOneMinusThirteenthRoot =
        computeOneMinusThirteenthRootDoubleDouble(normalizedDistancePowerStart, startThirteenthRoot);

    DoubleDoubleValue integratedSpinExcessDurationSeconds = zero;
    if (compareDoubleDouble(oneMinusNormalizedDistancePowerZero, zero) <= 0) {
        integratedSpinExcessDurationSeconds =
            multiplyDoubleDouble(effectiveSignedDurationSeconds, startOneMinusThirteenthRoot);
    } else {
        auto integrateForwardSpinExcessDurationSeconds = [&](
            const DoubleDoubleValue& intervalStartAgeSeconds,
            const DoubleDoubleValue& intervalDurationSeconds,
            const DoubleDoubleValue& intervalStartPowerUnclamped,
            const DoubleDoubleValue& intervalEndPowerUnclamped,
            const DoubleDoubleValue& intervalStartPowerClamped,
            const DoubleDoubleValue& intervalEndPowerClamped,
            const DoubleDoubleValue& intervalStartOneMinusThirteenthRoot,
            const DoubleDoubleValue& intervalStartThirteenthRoot,
            const DoubleDoubleValue& intervalEndOneMinusThirteenthRoot
        ) noexcept -> DoubleDoubleValue {
            DoubleDoubleValue clampedDurationSeconds = zero;
            DoubleDoubleValue unclampedDurationSeconds = intervalDurationSeconds;
            if (compareDoubleDouble(intervalStartPowerUnclamped, minimumDistancePower) < 0) {
                if (compareDoubleDouble(intervalEndPowerUnclamped, minimumDistancePower) <= 0) {
                    clampedDurationSeconds = intervalDurationSeconds;
                    unclampedDurationSeconds = zero;
                } else {
                    const DoubleDoubleValue unclampEpochAgeSeconds = multiplyDoubleDouble(
                        calibrationHorizon,
                        divideDoubleDouble(
                            subtractDoubleDouble(minimumDistancePower, normalizedDistancePowerZero),
                            oneMinusNormalizedDistancePowerZero
                        )
                    );
                    clampedDurationSeconds = clampDoubleDouble(
                        subtractDoubleDouble(unclampEpochAgeSeconds, intervalStartAgeSeconds),
                        zero,
                        intervalDurationSeconds
                    );
                    unclampedDurationSeconds = subtractDoubleDouble(intervalDurationSeconds, clampedDurationSeconds);
                }
            }

            const DoubleDoubleValue clampedSpinExcessDurationSeconds =
                multiplyDoubleDouble(clampedDurationSeconds, intervalStartOneMinusThirteenthRoot);
            DoubleDoubleValue unclampedSpinExcessDurationSeconds = zero;
            if (compareDoubleDouble(unclampedDurationSeconds, zero) > 0) {
                const DoubleDoubleValue relativeProgress = divideDoubleDouble(
                    multiplyDoubleDouble(
                        oneMinusNormalizedDistancePowerZero,
                        divideDoubleDouble(unclampedDurationSeconds, calibrationHorizon)
                    ),
                    intervalStartPowerClamped
                );
                if (std::abs(relativeProgress.highPart) < kTidalIntegralDoubleDoubleTaylorThreshold) {
                    DoubleDoubleValue binomialCoefficient = one;
                    DoubleDoubleValue progressPower = one;
                    DoubleDoubleValue meanFactorMinusOne = zero;
                    for (int termIndex = 1; termIndex <= kTidalIntegralDoubleDoubleTaylorTermCount; ++termIndex) {
                        const DoubleDoubleValue numeratorFactor =
                            makeDoubleDouble(static_cast<double>(1 - 13 * (termIndex - 1)));
                        const DoubleDoubleValue denominatorFactor =
                            makeDoubleDouble(static_cast<double>(13 * termIndex));
                        binomialCoefficient = divideDoubleDouble(
                            multiplyDoubleDouble(binomialCoefficient, numeratorFactor), denominatorFactor
                        );
                        progressPower = multiplyDoubleDouble(progressPower, relativeProgress);
                        const DoubleDoubleValue seriesTerm = divideDoubleDouble(
                            multiplyDoubleDouble(binomialCoefficient, progressPower),
                            makeDoubleDouble(static_cast<double>(termIndex + 1))
                        );
                        meanFactorMinusOne = addDoubleDouble(meanFactorMinusOne, seriesTerm);
                        if (std::abs(seriesTerm.highPart) <= std::abs(meanFactorMinusOne.highPart) * 1.0e-33) {
                            break;
                        }
                    }
                    unclampedSpinExcessDurationSeconds = multiplyDoubleDouble(
                        unclampedDurationSeconds,
                        subtractDoubleDouble(
                            intervalStartOneMinusThirteenthRoot,
                            multiplyDoubleDouble(intervalStartThirteenthRoot, meanFactorMinusOne)
                        )
                    );
                } else {
                    const DoubleDoubleValue thirteen = makeDoubleDouble(13.0);
                    const DoubleDoubleValue fourteen = makeDoubleDouble(14.0);
                    const DoubleDoubleValue endSpinExcessAntiderivative = divideDoubleDouble(
                        multiplyDoubleDouble(
                            intervalEndPowerClamped,
                            addDoubleDouble(one, multiplyDoubleDouble(thirteen, intervalEndOneMinusThirteenthRoot))
                        ),
                        fourteen
                    );
                    const DoubleDoubleValue startSpinExcessAntiderivative = divideDoubleDouble(
                        multiplyDoubleDouble(
                            intervalStartPowerClamped,
                            addDoubleDouble(one, multiplyDoubleDouble(thirteen, intervalStartOneMinusThirteenthRoot))
                        ),
                        fourteen
                    );
                    unclampedSpinExcessDurationSeconds = divideDoubleDouble(
                        multiplyDoubleDouble(
                            calibrationHorizon,
                            subtractDoubleDouble(endSpinExcessAntiderivative, startSpinExcessAntiderivative)
                        ),
                        oneMinusNormalizedDistancePowerZero
                    );
                }
            }
            return addDoubleDouble(clampedSpinExcessDurationSeconds, unclampedSpinExcessDurationSeconds);
        };

        if (compareDoubleDouble(effectiveSignedDurationSeconds, zero) >= 0) {
            integratedSpinExcessDurationSeconds = integrateForwardSpinExcessDurationSeconds(
                clampedStartAgeSeconds,
                effectiveSignedDurationSeconds,
                normalizedDistancePowerStartUnclamped,
                normalizedDistancePowerCurrentUnclamped,
                normalizedDistancePowerStart,
                normalizedDistancePowerCurrent,
                startOneMinusThirteenthRoot,
                startThirteenthRoot,
                currentOneMinusThirteenthRoot
            );
        } else {
            const DoubleDoubleValue reverseDurationSeconds = negateDoubleDouble(effectiveSignedDurationSeconds);
            integratedSpinExcessDurationSeconds = negateDoubleDouble(integrateForwardSpinExcessDurationSeconds(
                currentAgeSeconds,
                reverseDurationSeconds,
                normalizedDistancePowerCurrentUnclamped,
                normalizedDistancePowerStartUnclamped,
                normalizedDistancePowerCurrent,
                normalizedDistancePowerStart,
                currentOneMinusThirteenthRoot,
                currentThirteenthRoot,
                startOneMinusThirteenthRoot
            ));
        }
    }

    const DoubleDoubleValue unclampedSpinAngle = addDoubleDouble(
        multiplyDoubleDouble(presentSpinRate, effectiveSignedDurationSeconds),
        multiplyDoubleDouble(orbitalAngularMomentumScale, integratedSpinExcessDurationSeconds)
    );
    const DoubleDoubleValue lunarFloorSpinAngle =
        multiplyDoubleDouble(makeDoubleDouble(lunarMeanMotion), effectiveSignedDurationSeconds);
    outIntegratedSpinAngleRadians = (compareDoubleDouble(effectiveSignedDurationSeconds, zero) >= 0)
        ? maxDoubleDouble(unclampedSpinAngle, lunarFloorSpinAngle)
        : minDoubleDouble(unclampedSpinAngle, lunarFloorSpinAngle);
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
    evaluateTidalSpinAndPhaseDoubleDouble(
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
    const double synodicRate = std::max(state.spinAngularVelocityRadiansPerSecond - orbitalAngularRate, 1.0e-12);
    state.solarDaySeconds = kTwoPi / synodicRate;

    const DoubleDoubleValue orbitRevolutionsDoubleDouble =
        divideDoubleDouble(elapsedSecondsDoubleDouble, makeDoubleDouble(clampedOrbitalPeriodSeconds));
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
    evaluateTidalSpinAndPhaseDoubleDouble(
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
    const DoubleDoubleValue totalDeltaHourAngleDoubleDouble =
        maxDoubleDouble(subtractDoubleDouble(spinAngleDeltaDoubleDouble, deltaRightAscensionDoubleDouble), zero);
    const double totalDeltaHourAngleRadians = toDoubleValue(totalDeltaHourAngleDoubleDouble);

    double fullSolarDayCount =
        std::floor(toDoubleValue(divideDoubleDouble(totalDeltaHourAngleDoubleDouble, kTwoPiDoubleDouble)));
    DoubleDoubleValue remainderDeltaHourAngleDoubleDouble = subtractDoubleDouble(
        totalDeltaHourAngleDoubleDouble,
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
    arcParameters.totalDeltaHourAngleRadians = totalDeltaHourAngleRadians;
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
