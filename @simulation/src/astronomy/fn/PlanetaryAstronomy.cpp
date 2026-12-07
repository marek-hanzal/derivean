// Cohesive planetary astronomy kinematics module: Gough (1981) Faint Young Sun, Darwin/Goldreich-Soter tidal spin-down, USNO right ascension, rate-independent geological macro quanta, and GPU arc parameters (420 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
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
constexpr double kBoundaryToleranceSeconds = 1.0e-3;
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

double computeUnwrappedRightAscension(double orbitalLongitudeRadians, double axialObliquityRadians) noexcept {
    const double cosineObliquity = std::cos(axialObliquityRadians);
    const double sineOrbitalLongitude = std::sin(orbitalLongitudeRadians);
    const double cosineOrbitalLongitude = std::cos(orbitalLongitudeRadians);
    const double reductionRadians = std::atan2(
        (cosineObliquity - 1.0) * sineOrbitalLongitude * cosineOrbitalLongitude,
        cosineOrbitalLongitude * cosineOrbitalLongitude + cosineObliquity * sineOrbitalLongitude * sineOrbitalLongitude
    );
    return orbitalLongitudeRadians + reductionRadians;
}

// Evaluates Earth-Moon tidal spin state and exact closed-form integrated rotation phase over [0, elapsedSeconds].
// Darwin (1879) / Goldreich & Soter (1966) recession ODE da/dt = kappa * a^(-11/2) integrates analytically to
// a(tau) = a_now * u(tau)^(2/13), and total angular momentum conservation I*Omega + mu*sqrt(G*M*a) = const
// yields Omega(tau) = Omega_now + K_L * (1 - u(tau)^(1/13)) with exact closed-form integral over tau.
void evaluateTidalSpinAndPhase(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double& outEarthMoonDistanceMeters,
    double& outSpinAngularVelocityRadiansPerSecond,
    double& outIntegratedSpinAngleRadians
) noexcept {
    const double initialAgeSeconds = std::max(0.0, configuration.initialEpochAgeSeconds);
    const double elapsedSeconds = std::max(0.0, elapsedSimulationSeconds);
    const double currentAgeSeconds = initialAgeSeconds + elapsedSeconds;

    if (!configuration.enableTidalSpinEvolution) {
        outEarthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters;
        outSpinAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond;
        outIntegratedSpinAngleRadians = outSpinAngularVelocityRadiansPerSecond * elapsedSeconds;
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
    //   r = (1 - u_0) / T_cal, and x = (r * T) / u_start >= 0.
    // Evaluating Phi(T) = Omega_now * T + K_L * J avoids subtracting two O(5e13 rad) terms at 4.5 Gyr.
    // Substituting s = T * tau gives I = u_start^(1/13) * T * integral_0^1 (1 + x * tau)^(1/13) dtau.
    // Expanding (1 + x * tau)^p = sum_{k=0}^inf C(p, k) * (x * tau)^k and integrating over tau in [0, 1] yields:
    //   M(x) = integral_0^1 (1 + x * tau)^p dtau
    //        = 1 + (p / 2) * x + [p * (p - 1) / 6] * x^2 + [p * (p - 1) * (p - 2) / 24] * x^3 + ...
    // For p = 1/13:
    //   p / 2                       =  1 / 26
    //   p * (p - 1) / 6             = (1/13) * (-12/13) / 6 = -2 / 169
    //   p * (p - 1) * (p - 2) / 24  = (1/13) * (-12/13) * (-25/13) / 24 = 25 / 4394 (~5.69e-3)
    // Three well-conditioned regimes partition x >= 0:
    //   1. |x| < 1e-5: 3-term Taylor polynomial in x (omitted cubic <= 5.69e-18 << FP64 epsilon), avoiding
    //      transcendental calls and division by x, with J = T * [(1 - u_start^(1/13)) - u_start^(1/13) * x * (1/26 - (2/169)*x)].
    //   2. 1e-5 <= |x| < 0.5: cancellation-free small-x closed form M(x) - 1 = [expm1((14/13)*log1p(x)) - (14/13)*x] / ((14/13)*x),
    //      where (14/13)*log1p(x) < 0.44 stays O(1) so expm1 introduces no exponential amplification while maintaining
    //      ~1-2 ULP continuity across |x| = 1e-5.
    //   3. |x| >= 0.5: direct antiderivative F(u) = u - (13/14) * u^(14/13) = u * (1 + 13 * (1 - u^(1/13))) / 14,
    //      giving J = T_cal * (F(u_end) - F(u_start)) / (1 - u_0). Because 1 - u^(1/13) = -expm1(log(u)/13) uses exponent
    //      1/13 (not 14/13), log(u)/13 is 0 at u = 1 and O(1) even at u = 2.19e-8, avoiding both large-x expm1 amplification
    //      (~19x at 4.5 Gyr) and 14u - 13u^(14/13) subtraction loss near u = 1.
    // When u_unclamped(0) < u_floor = kMinimumNormalizedDistancePower, u(s) = max(u_unclamped(s), u_floor) stays
    // constant at u_floor over [0, T_clamped] until unclamp age t_unclamp = T_cal * (u_floor - u_0) / (1 - u_0),
    // contributing T_clamped * (1 - u_floor^(1/13)), and any remaining unclamped suffix [T_clamped, T] starts
    // smoothly at u = u_floor under the exact three-regime formula above.
    const double startNaturalLogarithmThirteenth = std::log(normalizedDistancePowerStart) / 13.0;
    const double startOneMinusThirteenthRoot = -std::expm1(startNaturalLogarithmThirteenth);
    const double startThirteenthRoot = std::exp(startNaturalLogarithmThirteenth);
    double integratedSpinExcessDurationSeconds = 0.0;
    if (oneMinusNormalizedDistancePowerZero <= 0.0) {
        integratedSpinExcessDurationSeconds = elapsedSeconds * startOneMinusThirteenthRoot;
    } else {
        double clampedDurationSeconds = 0.0;
        double unclampedDurationSeconds = elapsedSeconds;
        if (normalizedDistancePowerStartUnclamped < kMinimumNormalizedDistancePower) {
            if (normalizedDistancePowerCurrentUnclamped <= kMinimumNormalizedDistancePower) {
                clampedDurationSeconds = elapsedSeconds;
                unclampedDurationSeconds = 0.0;
            } else {
                const double unclampEpochAgeSeconds =
                    calibrationHorizon *
                    ((kMinimumNormalizedDistancePower - normalizedDistancePowerZero) /
                     oneMinusNormalizedDistancePowerZero);
                clampedDurationSeconds = std::clamp(unclampEpochAgeSeconds - initialAgeSeconds, 0.0, elapsedSeconds);
                unclampedDurationSeconds = elapsedSeconds - clampedDurationSeconds;
            }
        }

        const double clampedSpinExcessDurationSeconds = clampedDurationSeconds * startOneMinusThirteenthRoot;
        double unclampedSpinExcessDurationSeconds = 0.0;
        if (unclampedDurationSeconds > 0.0) {
            const double relativeProgress =
                (oneMinusNormalizedDistancePowerZero * (unclampedDurationSeconds / calibrationHorizon)) /
                normalizedDistancePowerStart;
            if (std::abs(relativeProgress) < kTidalIntegralTaylorThreshold) {
                unclampedSpinExcessDurationSeconds =
                    unclampedDurationSeconds *
                    (startOneMinusThirteenthRoot -
                     startThirteenthRoot * relativeProgress * ((1.0 / 26.0) - (2.0 / 169.0) * relativeProgress));
            } else if (std::abs(relativeProgress) < kTidalIntegralSmallProgressThreshold) {
                constexpr double kIntegratedDistancePowerExponent = 14.0 / 13.0;
                const double scaledRelativeProgress = kIntegratedDistancePowerExponent * relativeProgress;
                const double meanFactorMinusOne =
                    (std::expm1(kIntegratedDistancePowerExponent * std::log1p(relativeProgress)) -
                     scaledRelativeProgress) /
                    scaledRelativeProgress;
                unclampedSpinExcessDurationSeconds =
                    unclampedDurationSeconds * (startOneMinusThirteenthRoot - startThirteenthRoot * meanFactorMinusOne);
            } else {
                const double endSpinExcessAntiderivative =
                    normalizedDistancePowerCurrent * (1.0 + 13.0 * currentOneMinusThirteenthRoot) / 14.0;
                const double startSpinExcessAntiderivative =
                    normalizedDistancePowerStart * (1.0 + 13.0 * startOneMinusThirteenthRoot) / 14.0;
                unclampedSpinExcessDurationSeconds =
                    (calibrationHorizon * (endSpinExcessAntiderivative - startSpinExcessAntiderivative)) /
                    oneMinusNormalizedDistancePowerZero;
            }
        }
        integratedSpinExcessDurationSeconds = clampedSpinExcessDurationSeconds + unclampedSpinExcessDurationSeconds;
    }

    const double unclampedSpinAngle =
        presentSpinRate * elapsedSeconds + orbitalAngularMomentumScale * integratedSpinExcessDurationSeconds;
    outIntegratedSpinAngleRadians = std::max(unclampedSpinAngle, lunarMeanMotion * elapsedSeconds);
}

} // namespace

PlanetaryAstronomyState evaluatePlanetaryAstronomy(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds
) noexcept {
    PlanetaryAstronomyState state{};
    const double elapsedSeconds = std::max(0.0, elapsedSimulationSeconds);
    state.geologicalAgeSeconds = std::max(0.0, configuration.initialEpochAgeSeconds) + elapsedSeconds;

    // Gough (1981) continuous main-sequence solar luminosity evolution: S(t) = S_now / (1 + 0.4 * (1 - t / t_sun)).
    const double normalizedSolarAge =
        state.geologicalAgeSeconds / std::max(configuration.solarMainSequenceAgeSeconds, 1.0);
    const double goughFactor = std::max(0.1, 1.0 + 0.4 * (1.0 - normalizedSolarAge));
    state.solarConstantWattsPerSquareMeter =
        configuration.enableSolarInsolation
            ? (configuration.presentSolarConstantWattsPerSquareMeter / goughFactor)
            : 0.0;

    evaluateTidalSpinAndPhase(
        configuration,
        elapsedSeconds,
        state.earthMoonDistanceMeters,
        state.spinAngularVelocityRadiansPerSecond,
        state.integratedSpinAngleRadians
    );

    const double orbitalAngularRate = kTwoPi / std::max(configuration.orbitalPeriodSeconds, 1.0);
    state.siderealDaySeconds = kTwoPi / std::max(state.spinAngularVelocityRadiansPerSecond, 1.0e-12);
    const double synodicRate = std::max(state.spinAngularVelocityRadiansPerSecond - orbitalAngularRate, 1.0e-12);
    state.solarDaySeconds = kTwoPi / synodicRate;

    state.orbitalLongitudeRadians =
        configuration.initialOrbitalLongitudeRadians + orbitalAngularRate * elapsedSeconds;
    const double sineObliquity = std::sin(configuration.axialObliquityRadians);
    const double sineOrbitalLongitude = std::sin(state.orbitalLongitudeRadians);
    const double sineDeclination = std::clamp(sineObliquity * sineOrbitalLongitude, -1.0, 1.0);
    const double cosineDeclination = std::sqrt(std::max(0.0, 1.0 - sineDeclination * sineDeclination));
    state.solarDeclinationRadians = std::asin(sineDeclination);

    // USNO solar coordinates: smooth unwrapped equatorial right ascension alpha(lambda) on the tilted circular orbit (#82).
    const double rightAscensionRadians =
        computeUnwrappedRightAscension(state.orbitalLongitudeRadians, configuration.axialObliquityRadians);

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the West.
    state.subsolarWestAngleRadians =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - rightAscensionRadians;
    state.sunDirectionUnit = math::normalizeVector(math::Vector3Double{
        cosineDeclination * std::cos(state.subsolarWestAngleRadians),
        sineDeclination,
        cosineDeclination * std::sin(state.subsolarWestAngleRadians),
    });
    return state;
}

SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept {
    SolarIntervalArcParameters arcParameters{};
    if (!configuration.enableSolarInsolation || deltaSeconds <= 0.0) {
        return arcParameters;
    }

    const double clampedStartSeconds = std::max(0.0, startElapsedSeconds);
    const PlanetaryAstronomyState startState = evaluatePlanetaryAstronomy(configuration, clampedStartSeconds);
    const PlanetaryAstronomyState midpointState =
        evaluatePlanetaryAstronomy(configuration, clampedStartSeconds + 0.5 * deltaSeconds);

    // Compute exact spin-angle delta over [clampedStartSeconds, clampedStartSeconds + deltaSeconds] by advancing from
    // shifted epoch age so FP64 cancellation never degrades small intervals even at 4.5 Gyr (#80).
    PlanetaryOrbitConfiguration shiftedConfiguration = configuration;
    shiftedConfiguration.initialEpochAgeSeconds =
        std::max(0.0, configuration.initialEpochAgeSeconds) + clampedStartSeconds;
    double ignoredDistanceMeters = 0.0;
    double ignoredSpinRateRadiansPerSecond = 0.0;
    double spinAngleDeltaRadians = 0.0;
    evaluateTidalSpinAndPhase(
        shiftedConfiguration,
        deltaSeconds,
        ignoredDistanceMeters,
        ignoredSpinRateRadiansPerSecond,
        spinAngleDeltaRadians
    );

    const double orbitalAngularRate = kTwoPi / std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double startOrbitalLongitudeRadians = startState.orbitalLongitudeRadians;
    const double deltaOrbitalLongitudeRadians = orbitalAngularRate * deltaSeconds;
    const double endOrbitalLongitudeRadians = startOrbitalLongitudeRadians + deltaOrbitalLongitudeRadians;
    const double startRightAscensionRadians =
        computeUnwrappedRightAscension(startOrbitalLongitudeRadians, configuration.axialObliquityRadians);
    const double endRightAscensionRadians =
        computeUnwrappedRightAscension(endOrbitalLongitudeRadians, configuration.axialObliquityRadians);
    const double totalDeltaHourAngleRadians =
        std::max(0.0, spinAngleDeltaRadians - (endRightAscensionRadians - startRightAscensionRadians));

    const double fullSolarDayCount = std::floor(totalDeltaHourAngleRadians / kTwoPi);
    const double remainderDeltaHourAngleRadians =
        std::max(0.0, totalDeltaHourAngleRadians - fullSolarDayCount * kTwoPi);

    arcParameters.solarConstantWattsPerSquareMeter = midpointState.solarConstantWattsPerSquareMeter;
    arcParameters.midpointDeclinationRadians = midpointState.solarDeclinationRadians;
    arcParameters.startOrbitalLongitudeRadians = wrapAngleToMinusPiPi(startOrbitalLongitudeRadians);
    arcParameters.deltaOrbitalLongitudeRadians = deltaOrbitalLongitudeRadians;
    arcParameters.sineAxialObliquity = std::sin(configuration.axialObliquityRadians);
    arcParameters.startSubsolarWestRadians = wrapAngleToMinusPiPi(startState.subsolarWestAngleRadians);
    arcParameters.fullSolarDayCount = fullSolarDayCount;
    arcParameters.remainderDeltaHourAngleRadians = remainderDeltaHourAngleRadians;
    arcParameters.totalDeltaHourAngleRadians = totalDeltaHourAngleRadians;
    return arcParameters;
}

bool isGeologicalWarpDurationSeconds(
    double durationSeconds
) noexcept {
    return std::isfinite(durationSeconds) &&
           durationSeconds >= kCanonicalCenturySeconds - kBoundaryToleranceSeconds;
}

double computeCanonicalGeologicalEpochQuantumSeconds(
    double elapsedSimulationSeconds
) noexcept {
    const double clampedElapsedSeconds = std::max(0.0, elapsedSimulationSeconds);
    if (clampedElapsedSeconds < kCanonicalCenturySeconds - kBoundaryToleranceSeconds) {
        const double distanceToCenturyEpochSeconds = kCanonicalCenturySeconds - clampedElapsedSeconds;
        return std::min(kCanonicalJulianMonthSeconds, distanceToCenturyEpochSeconds);
    }
    if (clampedElapsedSeconds < kDeepGeologicalEpochStartSeconds - kBoundaryToleranceSeconds) {
        const double distanceToDeepEpochSeconds = kDeepGeologicalEpochStartSeconds - clampedElapsedSeconds;
        return std::min(kCanonicalCenturySeconds, distanceToDeepEpochSeconds);
    }
    return kCanonicalMillenniumSeconds;
}

double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& /*configuration*/,
    double elapsedSimulationSeconds,
    double remainingSeconds
) noexcept {
    if (!std::isfinite(remainingSeconds) || remainingSeconds <= 0.0) {
        return 0.0;
    }
    if (remainingSeconds < kCanonicalJulianMonthSeconds - kBoundaryToleranceSeconds) {
        if (remainingSeconds > kFullDaySeconds + kBoundaryToleranceSeconds) {
            return kFullDaySeconds;
        }
        if (remainingSeconds > kQuarterDaySeconds + kBoundaryToleranceSeconds) {
            return kQuarterDaySeconds;
        }
        return remainingSeconds;
    }

    const double geologicalEpochQuantumSeconds =
        computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationSeconds);
    if (remainingSeconds >= geologicalEpochQuantumSeconds - kBoundaryToleranceSeconds) {
        return std::min(remainingSeconds, geologicalEpochQuantumSeconds);
    }
    if (remainingSeconds >= kCanonicalCenturySeconds - kBoundaryToleranceSeconds) {
        return std::min(remainingSeconds, kCanonicalCenturySeconds);
    }
    return std::min(remainingSeconds, kCanonicalJulianMonthSeconds);
}

double computeCanonicalContinuousWarpQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double warpRateSecondsPerRealSecond
) noexcept {
    if (!std::isfinite(warpRateSecondsPerRealSecond) || warpRateSecondsPerRealSecond <= 0.0) {
        return 0.0;
    }
    // Geological deep-time warp tier (100y/s, 1ky/s, 100ky/s, 1My/s): ONE rate-independent epoch-aligned
    // schedule so display speed only paces time accumulation and never alters the physical step sequence.
    if (warpRateSecondsPerRealSecond >= kCanonicalCenturySeconds - kBoundaryToleranceSeconds) {
        return computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationSeconds);
    }
    // Seasonal orbital warp tier (1mo/s, 1y/s, 10y/s): shared exact 1/12 Julian year seasonal quantum.
    if (warpRateSecondsPerRealSecond >= kCanonicalJulianMonthSeconds - kBoundaryToleranceSeconds) {
        return kCanonicalJulianMonthSeconds;
    }
    // Diurnal orbital warp tier (e.g. 1d/s): diurnal-resolved sub-day quantum.
    return computeCanonicalMacroStepQuantumSeconds(configuration, 0.0, warpRateSecondsPerRealSecond);
}

double computeCanonicalOrbitalWarpStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& configuration,
    double elapsedSimulationSeconds,
    double pendingWarpSeconds,
    double warpRateSecondsPerRealSecond,
    bool isPendingWarpGeological
) noexcept {
    if (!std::isfinite(pendingWarpSeconds) || pendingWarpSeconds <= 1.0e-9) {
        return 0.0;
    }
    // Geological-tier pending requests (+100y..+1My, boundary-clamped remainders, or active geological
    // continuous warp >= 100y/s) take precedence over any lower-tier stored warp rate (e.g. seasonal
    // 1 y/s retained while paused) so discrete geological jumps never degrade to seasonal/diurnal steps (#97).
    if (isPendingWarpGeological) {
        const double geologicalEpochQuantumSeconds =
            computeCanonicalGeologicalEpochQuantumSeconds(elapsedSimulationSeconds);
        const double quantumSnapEpsilonSeconds = std::max(1.0e-6, geologicalEpochQuantumSeconds * 1.0e-12);
        if (geologicalEpochQuantumSeconds <= 0.0 ||
            pendingWarpSeconds < geologicalEpochQuantumSeconds - quantumSnapEpsilonSeconds) {
            return 0.0;
        }
        return geologicalEpochQuantumSeconds;
    }
    if (std::isfinite(warpRateSecondsPerRealSecond) && warpRateSecondsPerRealSecond > 0.0) {
        const double continuousQuantumSeconds = computeCanonicalContinuousWarpQuantumSeconds(
            configuration, elapsedSimulationSeconds, warpRateSecondsPerRealSecond
        );
        const double quantumSnapEpsilonSeconds = std::max(1.0e-6, continuousQuantumSeconds * 1.0e-12);
        if (continuousQuantumSeconds <= 0.0 ||
            pendingWarpSeconds < continuousQuantumSeconds - quantumSnapEpsilonSeconds) {
            return 0.0;
        }
        return continuousQuantumSeconds;
    }
    // Diurnal / seasonal discrete orbital jumps (< 100 y: +1d, +10d, +100d, +1y, +10y).
    return computeCanonicalMacroStepQuantumSeconds(
        configuration, elapsedSimulationSeconds, pendingWarpSeconds
    );
}

} // namespace derivean::simulation::astronomy
