// Cohesive planetary astronomy kinematics module: Gough (1981) Faint Young Sun, Darwin/Goldreich-Soter tidal spin-down, USNO right ascension, split-clock high-precision phase evaluation, clock-derived epoch/step tolerances, and GPU arc parameters (663 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"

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
constexpr double kTidalIntegralTaylorThreshold = 1.0e-5;
constexpr double kTidalIntegralSmallProgressThreshold = 0.5;
constexpr double kMinimumNormalizedDistancePower = 1.0e-12;

double wrapAngleToMinusPiPi(double angleRadians) noexcept {
    double wrapped = std::remainder(angleRadians, kTwoPi);
    if (wrapped <= -std::numbers::pi) {
        wrapped += kTwoPi;
    } else if (wrapped > std::numbers::pi) {
        wrapped -= kTwoPi;
    }
    return wrapped;
}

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

// Evaluates Earth-Moon tidal spin state and exact closed-form integrated rotation phase over [0, signedDurationSeconds].
// Darwin (1879) / Goldreich & Soter (1966) recession ODE da/dt = kappa * a^(-11/2) integrates analytically to
// a(tau) = a_now * u(tau)^(2/13), and total angular momentum conservation I*Omega + mu*sqrt(G*M*a) = const
// yields Omega(tau) = Omega_now + K_L * (1 - u(tau)^(1/13)) with exact closed-form integral over tau.
void evaluateTidalSpinAndPhaseSigned(
    const PlanetaryOrbitConfiguration& configuration,
    double signedDurationSeconds,
    double& outEarthMoonDistanceMeters,
    double& outSpinAngularVelocityRadiansPerSecond,
    double& outIntegratedSpinAngleRadians
) noexcept {
    const double initialAgeSeconds = std::max(0.0, configuration.initialEpochAgeSeconds);
    const double currentAgeSeconds = std::max(0.0, initialAgeSeconds + signedDurationSeconds);

    if (!configuration.enableTidalSpinEvolution) {
        outEarthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters;
        outSpinAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond;
        outIntegratedSpinAngleRadians = outSpinAngularVelocityRadiansPerSecond * signedDurationSeconds;
        return;
    }

    const double presentDistance = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const double initialDistance = std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, presentDistance);
    const double calibrationHorizon = std::max(configuration.tidalCalibrationHorizonSeconds, 1.0);

    const double normalizedInitialDistance = initialDistance / presentDistance;
    const double normalizedDistancePowerZero = std::pow(normalizedInitialDistance, 6.5); // x_0^(13/2)
    const double oneMinusNormalizedDistancePowerZero = 1.0 - normalizedDistancePowerZero;

    const double normalizedDistancePowerStartUnclamped =
        normalizedDistancePowerZero + oneMinusNormalizedDistancePowerZero * (initialAgeSeconds / calibrationHorizon);
    const double normalizedDistancePowerCurrentUnclamped =
        normalizedDistancePowerZero + oneMinusNormalizedDistancePowerZero * (currentAgeSeconds / calibrationHorizon);
    const double normalizedDistancePowerStart =
        std::max(normalizedDistancePowerStartUnclamped, kMinimumNormalizedDistancePower);
    const double normalizedDistancePowerCurrent =
        std::max(normalizedDistancePowerCurrentUnclamped, kMinimumNormalizedDistancePower);

    outEarthMoonDistanceMeters = presentDistance * std::pow(normalizedDistancePowerCurrent, 2.0 / 13.0);

    const double totalMass = configuration.earthMassKilograms + configuration.moonMassKilograms;
    const double reducedMass =
        (configuration.earthMassKilograms * configuration.moonMassKilograms) / std::max(totalMass, 1.0);
    const double orbitalAngularMomentumScale =
        (reducedMass * std::sqrt(kGravitationalConstantCubicMetersPerKilogramSecondSquared * totalMass * presentDistance)) /
        std::max(configuration.earthMomentOfInertiaKilogramMetersSquared, 1.0);

    const double presentSpinRate = configuration.presentSiderealAngularVelocityRadiansPerSecond;
    const double lunarMeanMotion = std::sqrt(
        (kGravitationalConstantCubicMetersPerKilogramSecondSquared * totalMass) /
        (outEarthMoonDistanceMeters * outEarthMoonDistanceMeters * outEarthMoonDistanceMeters)
    );
    const double currentNaturalLogarithmThirteenth = std::log(normalizedDistancePowerCurrent) / 13.0;
    const double currentOneMinusThirteenthRoot = -std::expm1(currentNaturalLogarithmThirteenth);
    const double rawSpinRate = presentSpinRate + orbitalAngularMomentumScale * currentOneMinusThirteenthRoot;
    outSpinAngularVelocityRadiansPerSecond = std::max(rawSpinRate, lunarMeanMotion);

    // Exact closed-form tidal spin-excess integral:
    //   J = integral_0^T (1 - u(s)^(1/13)) ds = T - I,  where I = integral_0^T (u_start + r * s)^(1/13) ds,
    //   r = (1 - u_0) / T_cal, and x = (r * T) / u_start.
    // Evaluating Phi(T) = Omega_now * T + K_L * J avoids subtracting two O(5e13 rad) terms at 4.5 Gyr.
    // Substituting s = T * tau gives I = u_start^(1/13) * T * integral_0^1 (1 + x * tau)^(1/13) dtau.
    // Expanding (1 + x * tau)^p = sum_{k=0}^inf C(p, k) * (x * tau)^k and integrating over tau in [0, 1] yields:
    //   M(x) = integral_0^1 (1 + x * tau)^p dtau
    //        = 1 + (p / 2) * x + [p * (p - 1) / 6] * x^2 + [p * (p - 1) * (p - 2) / 24] * x^3 + ...
    // For p = 1/13:
    //   p / 2                       =  1 / 26
    //   p * (p - 1) / 6             = (1/13) * (-12/13) / 6 = -2 / 169
    //   p * (p - 1) * (p - 2) / 24  = (1/13) * (-12/13) * (-25/13) / 24 = 25 / 4394 (~5.69e-3)
    // Three well-conditioned regimes partition x:
    //   1. |x| < 1e-5: 3-term Taylor polynomial in x (omitted cubic <= 5.69e-18 << FP64 epsilon), avoiding
    //      transcendental calls and division by x, with J = T * [(1 - u_start^(1/13)) - u_start^(1/13) * x * (1/26 - (2/169)*x)].
    //   2. 1e-5 <= |x| < 0.5: cancellation-free small-x closed form M(x) - 1 = [expm1((14/13)*log1p(x)) - (14/13)*x] / ((14/13)*x),
    //      where (14/13)*log1p(x) stays O(1) so expm1 introduces no exponential amplification while maintaining
    //      ~1-2 ULP continuity across |x| = 1e-5.
    //   3. |x| >= 0.5: direct antiderivative F(u) = u - (13/14) * u^(14/13) = u * (1 + 13 * (1 - u^(1/13))) / 14,
    //      giving J = T_cal * (F(u_end) - F(u_start)) / (1 - u_0). Because 1 - u^(1/13) = -expm1(log(u)/13) uses exponent
    //      1/13 (not 14/13), log(u)/13 is 0 at u = 1 and O(1) even at u = 2.19e-8, avoiding both large-x expm1 amplification
    //      (~19x at 4.5 Gyr) and 14u - 13u^(14/13) subtraction loss near u = 1.
    // When u_unclamped(0) < u_floor = kMinimumNormalizedDistancePower, u(s) = max(u_unclamped(s), u_floor) stays
    // constant at u_floor over [0, T_clamped] until unclamp age t_unclamp = T_cal * (u_floor - u_0) / (1 - u_0),
    // contributing T_clamped * (1 - u_floor^(1/13)), and any remaining unclamped suffix [T_clamped, T] starts
    // smoothly at u = u_floor under the exact three-regime formula above (#139 v3). Signed local offsets (#132)
    // integrate over [min(t_start, t_end), max(t_start, t_end)] and apply the direction sign cleanly.
    const double startNaturalLogarithmThirteenth = std::log(normalizedDistancePowerStart) / 13.0;
    const double startOneMinusThirteenthRoot = -std::expm1(startNaturalLogarithmThirteenth);
    double integratedSpinExcessDurationSeconds = 0.0;
    if (oneMinusNormalizedDistancePowerZero <= 0.0) {
        integratedSpinExcessDurationSeconds = signedDurationSeconds * startOneMinusThirteenthRoot;
    } else {
        auto integrateForwardSpinExcessDurationSeconds = [&](
            double intervalStartAgeSeconds,
            double intervalDurationSeconds,
            double intervalStartPowerUnclamped,
            double intervalEndPowerUnclamped,
            double intervalStartPowerClamped,
            double intervalEndPowerClamped,
            double intervalStartOneMinusThirteenthRoot,
            double intervalStartThirteenthRoot,
            double intervalEndOneMinusThirteenthRoot
        ) noexcept -> double {
            double clampedDurationSeconds = 0.0;
            double unclampedDurationSeconds = intervalDurationSeconds;
            if (intervalStartPowerUnclamped < kMinimumNormalizedDistancePower) {
                if (intervalEndPowerUnclamped <= kMinimumNormalizedDistancePower) {
                    clampedDurationSeconds = intervalDurationSeconds;
                    unclampedDurationSeconds = 0.0;
                } else {
                    const double unclampEpochAgeSeconds =
                        calibrationHorizon *
                        ((kMinimumNormalizedDistancePower - normalizedDistancePowerZero) /
                         oneMinusNormalizedDistancePowerZero);
                    clampedDurationSeconds =
                        std::clamp(unclampEpochAgeSeconds - intervalStartAgeSeconds, 0.0, intervalDurationSeconds);
                    unclampedDurationSeconds = intervalDurationSeconds - clampedDurationSeconds;
                }
            }

            const double clampedSpinExcessDurationSeconds =
                clampedDurationSeconds * intervalStartOneMinusThirteenthRoot;
            double unclampedSpinExcessDurationSeconds = 0.0;
            if (unclampedDurationSeconds > 0.0) {
                const double relativeProgress =
                    (oneMinusNormalizedDistancePowerZero * (unclampedDurationSeconds / calibrationHorizon)) /
                    intervalStartPowerClamped;
                if (std::abs(relativeProgress) < kTidalIntegralTaylorThreshold) {
                    unclampedSpinExcessDurationSeconds =
                        unclampedDurationSeconds *
                        (intervalStartOneMinusThirteenthRoot -
                         intervalStartThirteenthRoot * relativeProgress *
                             ((1.0 / 26.0) - (2.0 / 169.0) * relativeProgress));
                } else if (std::abs(relativeProgress) < kTidalIntegralSmallProgressThreshold) {
                    constexpr double kIntegratedDistancePowerExponent = 14.0 / 13.0;
                    const double scaledRelativeProgress = kIntegratedDistancePowerExponent * relativeProgress;
                    const double meanFactorMinusOne =
                        (std::expm1(kIntegratedDistancePowerExponent * std::log1p(relativeProgress)) -
                         scaledRelativeProgress) /
                        scaledRelativeProgress;
                    unclampedSpinExcessDurationSeconds =
                        unclampedDurationSeconds *
                        (intervalStartOneMinusThirteenthRoot - intervalStartThirteenthRoot * meanFactorMinusOne);
                } else {
                    const double endSpinExcessAntiderivative =
                        intervalEndPowerClamped * (1.0 + 13.0 * intervalEndOneMinusThirteenthRoot) / 14.0;
                    const double startSpinExcessAntiderivative =
                        intervalStartPowerClamped * (1.0 + 13.0 * intervalStartOneMinusThirteenthRoot) / 14.0;
                    unclampedSpinExcessDurationSeconds =
                        (calibrationHorizon * (endSpinExcessAntiderivative - startSpinExcessAntiderivative)) /
                        oneMinusNormalizedDistancePowerZero;
                }
            }
            return clampedSpinExcessDurationSeconds + unclampedSpinExcessDurationSeconds;
        };

        if (signedDurationSeconds >= 0.0) {
            const double startThirteenthRoot = std::exp(startNaturalLogarithmThirteenth);
            integratedSpinExcessDurationSeconds = integrateForwardSpinExcessDurationSeconds(
                initialAgeSeconds,
                signedDurationSeconds,
                normalizedDistancePowerStartUnclamped,
                normalizedDistancePowerCurrentUnclamped,
                normalizedDistancePowerStart,
                normalizedDistancePowerCurrent,
                startOneMinusThirteenthRoot,
                startThirteenthRoot,
                currentOneMinusThirteenthRoot
            );
        } else {
            const double reverseDurationSeconds = initialAgeSeconds - currentAgeSeconds;
            const double currentThirteenthRoot = std::exp(currentNaturalLogarithmThirteenth);
            integratedSpinExcessDurationSeconds = -integrateForwardSpinExcessDurationSeconds(
                currentAgeSeconds,
                reverseDurationSeconds,
                normalizedDistancePowerCurrentUnclamped,
                normalizedDistancePowerStartUnclamped,
                normalizedDistancePowerCurrent,
                normalizedDistancePowerStart,
                currentOneMinusThirteenthRoot,
                currentThirteenthRoot,
                startOneMinusThirteenthRoot
            );
        }
    }

    const double unclampedSpinAngle =
        presentSpinRate * signedDurationSeconds + orbitalAngularMomentumScale * integratedSpinExcessDurationSeconds;
    outIntegratedSpinAngleRadians = (signedDurationSeconds >= 0.0)
        ? std::max(unclampedSpinAngle, lunarMeanMotion * signedDurationSeconds)
        : std::min(unclampedSpinAngle, lunarMeanMotion * signedDurationSeconds);
}

} // namespace

PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    const time::SimulationClock& elapsedSimulationClock
) noexcept {
    PlanetaryAstronomyState state{};
    time::SimulationClock clampedClock = time::clampNonNegativeSimulationClock(elapsedSimulationClock);
    if (clampedClock.epochSeconds < 0.0) {
        clampedClock = time::normalizeSimulationClock(clampedClock);
    }
    const double epochSeconds = std::max(0.0, clampedClock.epochSeconds);
    const double localSeconds = clampedClock.localSeconds;
    const double totalElapsedSeconds = std::max(0.0, time::toTotalSeconds(clampedClock));
    state.geologicalAgeSeconds = std::max(0.0, configuration.initialEpochAgeSeconds) + totalElapsedSeconds;

    // Gough (1981) continuous main-sequence solar luminosity evolution: S(t) = S_now / (1 + 0.4 * (1 - t / t_sun)).
    const double normalizedSolarAge =
        state.geologicalAgeSeconds / std::max(configuration.solarMainSequenceAgeSeconds, 1.0);
    const double goughFactor = std::max(0.1, 1.0 + 0.4 * (1.0 - normalizedSolarAge));
    state.solarConstantWattsPerSquareMeter =
        configuration.enableSolarInsolation
            ? (configuration.presentSolarConstantWattsPerSquareMeter / goughFactor)
            : 0.0;

    // Exact semigroup split Phi(T_epoch + t_local) = Phi(T_epoch) + DeltaPhi(T_epoch -> T_epoch + t_local) (#132).
    // Evaluating the local offset from an epoch-shifted configuration keeps full 53-bit angular increment
    // precision for 1/60 s live ticks even at 9 My and 4.5 Gyr where ulp(Phi(T_epoch)) >> Omega * (1/60 s).
    if (localSeconds == 0.0) {
        evaluateTidalSpinAndPhaseSigned(
            configuration,
            epochSeconds,
            state.earthMoonDistanceMeters,
            state.spinAngularVelocityRadiansPerSecond,
            state.integratedSpinAngleRadians
        );
        state.wrappedIntegratedSpinAngleRadians = wrapAngleToMinusPiPi(state.integratedSpinAngleRadians);
    } else if (epochSeconds == 0.0) {
        const double clampedLocalSeconds = std::max(0.0, localSeconds);
        evaluateTidalSpinAndPhaseSigned(
            configuration,
            clampedLocalSeconds,
            state.earthMoonDistanceMeters,
            state.spinAngularVelocityRadiansPerSecond,
            state.integratedSpinAngleRadians
        );
        state.wrappedIntegratedSpinAngleRadians = wrapAngleToMinusPiPi(state.integratedSpinAngleRadians);
    } else {
        double ignoredEpochDistanceMeters = 0.0;
        double ignoredEpochSpinRateRadiansPerSecond = 0.0;
        double epochSpinAngleRadians = 0.0;
        evaluateTidalSpinAndPhaseSigned(
            configuration,
            epochSeconds,
            ignoredEpochDistanceMeters,
            ignoredEpochSpinRateRadiansPerSecond,
            epochSpinAngleRadians
        );

        PlanetaryOrbitConfiguration epochShiftedConfiguration = configuration;
        epochShiftedConfiguration.initialEpochAgeSeconds =
            std::max(0.0, configuration.initialEpochAgeSeconds) + epochSeconds;
        double localSpinAngleDeltaRadians = 0.0;
        evaluateTidalSpinAndPhaseSigned(
            epochShiftedConfiguration,
            localSeconds,
            state.earthMoonDistanceMeters,
            state.spinAngularVelocityRadiansPerSecond,
            localSpinAngleDeltaRadians
        );

        state.integratedSpinAngleRadians = epochSpinAngleRadians + localSpinAngleDeltaRadians;
        state.wrappedIntegratedSpinAngleRadians = wrapAngleToMinusPiPi(
            wrapAngleToMinusPiPi(epochSpinAngleRadians) + wrapAngleToMinusPiPi(localSpinAngleDeltaRadians)
        );
    }

    const double orbitalAngularRate = kTwoPi / std::max(configuration.orbitalPeriodSeconds, 1.0);
    state.siderealDaySeconds = kTwoPi / std::max(state.spinAngularVelocityRadiansPerSecond, 1.0e-12);
    const double synodicRate = std::max(state.spinAngularVelocityRadiansPerSecond - orbitalAngularRate, 1.0e-12);
    state.solarDaySeconds = kTwoPi / synodicRate;

    const double epochOrbitalLongitudeRadians =
        configuration.initialOrbitalLongitudeRadians + orbitalAngularRate * epochSeconds;
    const double localOrbitalLongitudeDeltaRadians = orbitalAngularRate * localSeconds;
    state.orbitalLongitudeRadians = epochOrbitalLongitudeRadians + localOrbitalLongitudeDeltaRadians;
    state.wrappedOrbitalLongitudeRadians = wrapAngleToMinusPiPi(
        wrapAngleToMinusPiPi(epochOrbitalLongitudeRadians) + wrapAngleToMinusPiPi(localOrbitalLongitudeDeltaRadians)
    );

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
    const double wrappedRightAscensionRadians = state.wrappedOrbitalLongitudeRadians + rightAscensionReductionRadians;

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the West.
    state.subsolarWestAngleRadians =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - unwrappedRightAscensionRadians;
    state.wrappedSubsolarWestAngleRadians = wrapAngleToMinusPiPi(
        configuration.initialSpinPhaseRadians + state.wrappedIntegratedSpinAngleRadians - wrappedRightAscensionRadians
    );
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

    // Compute exact spin-angle delta over [clampedStartClock, clampedStartClock + deltaSeconds] by advancing from
    // shifted epoch age so FP64 cancellation never degrades small intervals even at 4.5 Gyr (#80, #132).
    PlanetaryOrbitConfiguration shiftedConfiguration = configuration;
    shiftedConfiguration.initialEpochAgeSeconds =
        std::max(0.0, configuration.initialEpochAgeSeconds) + time::toTotalSeconds(clampedStartClock);
    double ignoredDistanceMeters = 0.0;
    double ignoredSpinRateRadiansPerSecond = 0.0;
    double spinAngleDeltaRadians = 0.0;
    evaluateTidalSpinAndPhaseSigned(
        shiftedConfiguration,
        deltaSeconds,
        ignoredDistanceMeters,
        ignoredSpinRateRadiansPerSecond,
        spinAngleDeltaRadians
    );

    const double orbitalAngularRate = kTwoPi / std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double startWrappedOrbitalLongitudeRadians = startState.wrappedOrbitalLongitudeRadians;
    const double deltaOrbitalLongitudeRadians = orbitalAngularRate * deltaSeconds;
    const double endWrappedOrbitalLongitudeRadians = wrapAngleToMinusPiPi(
        startWrappedOrbitalLongitudeRadians + wrapAngleToMinusPiPi(deltaOrbitalLongitudeRadians)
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
    const double deltaRightAscensionRadians =
        deltaOrbitalLongitudeRadians + (endRightAscensionReductionRadians - startRightAscensionReductionRadians);
    const double totalDeltaHourAngleRadians = std::max(0.0, spinAngleDeltaRadians - deltaRightAscensionRadians);

    const double fullSolarDayCount = std::floor(totalDeltaHourAngleRadians / kTwoPi);
    const double remainderDeltaHourAngleRadians =
        std::max(0.0, totalDeltaHourAngleRadians - fullSolarDayCount * kTwoPi);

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
