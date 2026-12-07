// Cohesive planetary astronomy module: Gough (1981) Faint Young Sun, Darwin/Goldreich-Soter continuous tidal spin-down,
// USNO unwrapped right ascension (#82), continuous phase-aware sunlit arc integral (#80, #109), and canonical macro quanta (388 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

namespace {

constexpr double kGravitationalConstantCubicMetersPerKilogramSecondSquared = 6.67430e-11;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kQuarterDaySeconds = 21600.0;
constexpr double kFullDaySeconds = 86400.0;
constexpr double kCanonicalJulianMonthSeconds = 2629800.0; // Exact 1/12 of a 365.25-day Julian year (30.4375 d)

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
    const double cosObliquity = std::cos(axialObliquityRadians);
    const double sinLambda = std::sin(orbitalLongitudeRadians);
    const double cosLambda = std::cos(orbitalLongitudeRadians);
    const double reductionRadians = std::atan2(
        (cosObliquity - 1.0) * sinLambda * cosLambda,
        cosLambda * cosLambda + cosObliquity * sinLambda * sinLambda
    );
    return orbitalLongitudeRadians + reductionRadians;
}

// Integrates max(0, sinLat*sinDec + cosLat*cosDec*cos(H)) dH over a single sub-interval [hStart, hEnd] in [-pi, +pi].
// Uses sin(b) - sin(a) = 2 * cos((a+b)/2) * sin((b-a)/2) to eliminate FP cancellation on tiny 60 Hz arcs (#80).
double integrateSunlitHourAngleArc(
    double hStart,
    double hEnd,
    double sinLatSinDec,
    double cosLatCosDec,
    double sunsetHourAngleRadians
) noexcept {
    const double clampedStart = std::max(hStart, -sunsetHourAngleRadians);
    const double clampedEnd = std::min(hEnd, sunsetHourAngleRadians);
    if (clampedEnd <= clampedStart) {
        return 0.0;
    }
    const double span = clampedEnd - clampedStart;
    const double midpoint = 0.5 * (clampedStart + clampedEnd);
    const double sinDifference = 2.0 * std::cos(midpoint) * std::sin(0.5 * span);
    return sinLatSinDec * span + cosLatCosDec * sinDifference;
}

double evaluateContinuousArcMeanCosineZenith(
    const math::Vector3Double& unitSurfaceNormal,
    const SolarIntervalArcParameters& arc
) noexcept {
    const double sinLat = std::clamp(unitSurfaceNormal.coordinateY, -1.0, 1.0);
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
    const double sinDec = std::sin(arc.midpointDeclinationRadians);
    const double cosDec = std::cos(arc.midpointDeclinationRadians);
    const double sinLatSinDec = sinLat * sinDec;
    const double cosLatCosDec = cosLat * cosDec;

    double sunsetHourAngle = 0.0;
    if (cosLatCosDec <= 1.0e-12) {
        if (sinLatSinDec <= 0.0) {
            return 0.0;
        }
        sunsetHourAngle = std::numbers::pi;
    } else if (-sinLatSinDec >= cosLatCosDec) {
        return 0.0;
    } else if (-sinLatSinDec <= -cosLatCosDec) {
        sunsetHourAngle = std::numbers::pi;
    } else {
        sunsetHourAngle = std::acos(std::clamp(-sinLatSinDec / cosLatCosDec, -1.0, 1.0));
    }

    const double cellWestLongitude =
        (cosLat > 1.0e-12) ? std::atan2(unitSurfaceNormal.coordinateZ, unitSurfaceNormal.coordinateX) : 0.0;
    const double h0 = wrapAngleToMinusPiPi(arc.startSubsolarWestRadians - cellWestLongitude);
    if (arc.totalDeltaHourAngleRadians <= 1.0e-12) {
        return std::max(0.0, sinLatSinDec + cosLatCosDec * std::cos(h0));
    }

    const double fullDayIntegral =
        2.0 * (sinLatSinDec * sunsetHourAngle + cosLatCosDec * std::sin(sunsetHourAngle));
    const double h1 = h0 + arc.remainderDeltaHourAngleRadians;
    double remainderIntegral = 0.0;
    if (h1 <= std::numbers::pi) {
        remainderIntegral = integrateSunlitHourAngleArc(h0, h1, sinLatSinDec, cosLatCosDec, sunsetHourAngle);
    } else {
        remainderIntegral =
            integrateSunlitHourAngleArc(h0, std::numbers::pi, sinLatSinDec, cosLatCosDec, sunsetHourAngle) +
            integrateSunlitHourAngleArc(-std::numbers::pi, h1 - kTwoPi, sinLatSinDec, cosLatCosDec, sunsetHourAngle);
    }
    return std::max(0.0, (arc.fullSolarDayCount * fullDayIntegral + remainderIntegral) / arc.totalDeltaHourAngleRadians);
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
    const double uZero = std::pow(normalizedInitialDistance, 6.5); // x_0^(13/2)
    const double uRatePerSecond = (1.0 - uZero) / calibrationHorizon;

    const double uStart = std::max(uZero + uRatePerSecond * initialAgeSeconds, 1.0e-12);
    const double uCurrent = std::max(uZero + uRatePerSecond * currentAgeSeconds, 1.0e-12);

    outEarthMoonDistanceMeters = presentDistance * std::pow(uCurrent, 2.0 / 13.0);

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
    const double rawSpinRate = presentSpinRate + orbitalAngularMomentumScale * (1.0 - std::pow(uCurrent, 1.0 / 13.0));
    outSpinAngularVelocityRadiansPerSecond = std::max(rawSpinRate, lunarMeanMotion);

    // Exact closed-form integral of (uStart + uRate * s)^(1/13) ds over [0, elapsedSeconds],
    // using a 3-term Taylor expansion when uRate*dt / uStart < 1e-5 to eliminate FP64 cancellation at 60 Hz.
    const double relativeProgress = (uRatePerSecond * elapsedSeconds) / uStart;
    double integralOfUOneThirteenth = 0.0;
    if (std::abs(relativeProgress) < 1.0e-5) {
        const double uStartRoot = std::pow(uStart, 1.0 / 13.0);
        integralOfUOneThirteenth =
            uStartRoot * elapsedSeconds *
            (1.0 + (1.0 / 26.0) * relativeProgress - (4.0 / 1014.0) * relativeProgress * relativeProgress);
    } else if (uRatePerSecond > 0.0) {
        integralOfUOneThirteenth =
            (13.0 / (14.0 * uRatePerSecond)) *
            (std::pow(uCurrent, 14.0 / 13.0) - std::pow(uStart, 14.0 / 13.0));
    } else {
        integralOfUOneThirteenth = std::pow(uStart, 1.0 / 13.0) * elapsedSeconds;
    }

    const double unclampedSpinAngle =
        (presentSpinRate + orbitalAngularMomentumScale) * elapsedSeconds -
        orbitalAngularMomentumScale * integralOfUOneThirteenth;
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
    const double sinObliquity = std::sin(configuration.axialObliquityRadians);
    const double sinLambda = std::sin(state.orbitalLongitudeRadians);
    const double sinDeclination = std::clamp(sinObliquity * sinLambda, -1.0, 1.0);
    const double cosDeclination = std::sqrt(std::max(0.0, 1.0 - sinDeclination * sinDeclination));
    state.solarDeclinationRadians = std::asin(sinDeclination);

    // USNO solar coordinates: smooth unwrapped equatorial right ascension alpha(lambda) on the tilted circular orbit (#82).
    const double rightAscensionRadians =
        computeUnwrappedRightAscension(state.orbitalLongitudeRadians, configuration.axialObliquityRadians);

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the West.
    state.subsolarWestAngleRadians =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - rightAscensionRadians;
    state.sunDirectionUnit = math::normalizeVector(math::Vector3Double{
        cosDeclination * std::cos(state.subsolarWestAngleRadians),
        sinDeclination,
        cosDeclination * std::sin(state.subsolarWestAngleRadians),
    });
    return state;
}

SolarIntervalArcParameters computeSolarIntervalArcParameters(
    const PlanetaryOrbitConfiguration& configuration,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept {
    SolarIntervalArcParameters arc{};
    if (!configuration.enableSolarInsolation || deltaSeconds <= 0.0) {
        return arc;
    }

    const double clampedStart = std::max(0.0, startElapsedSeconds);
    const PlanetaryAstronomyState startState = evaluatePlanetaryAstronomy(configuration, clampedStart);
    const PlanetaryAstronomyState midState = evaluatePlanetaryAstronomy(configuration, clampedStart + 0.5 * deltaSeconds);

    // Compute exact spin-angle delta over [clampedStart, clampedStart + deltaSeconds] by advancing from
    // shifted epoch age so FP64 cancellation never degrades small intervals even at 4.5 Gyr (#80).
    PlanetaryOrbitConfiguration shiftedConfig = configuration;
    shiftedConfig.initialEpochAgeSeconds = std::max(0.0, configuration.initialEpochAgeSeconds) + clampedStart;
    double ignoredDistance = 0.0;
    double ignoredSpinRate = 0.0;
    double spinAngleDelta = 0.0;
    evaluateTidalSpinAndPhase(shiftedConfig, deltaSeconds, ignoredDistance, ignoredSpinRate, spinAngleDelta);

    const double orbitalAngularRate = kTwoPi / std::max(configuration.orbitalPeriodSeconds, 1.0);
    const double startLambda = startState.orbitalLongitudeRadians;
    const double endLambda = startLambda + orbitalAngularRate * deltaSeconds;
    const double startRA = computeUnwrappedRightAscension(startLambda, configuration.axialObliquityRadians);
    const double endRA = computeUnwrappedRightAscension(endLambda, configuration.axialObliquityRadians);
    const double totalDeltaH = std::max(0.0, spinAngleDelta - (endRA - startRA));

    const double fullDays = std::floor(totalDeltaH / kTwoPi);
    const double remDeltaH = std::max(0.0, totalDeltaH - fullDays * kTwoPi);

    arc.solarConstantWattsPerSquareMeter = midState.solarConstantWattsPerSquareMeter;
    arc.midpointDeclinationRadians = midState.solarDeclinationRadians;
    arc.startSubsolarWestRadians = wrapAngleToMinusPiPi(startState.subsolarWestAngleRadians);
    arc.fullSolarDayCount = fullDays;
    arc.remainderDeltaHourAngleRadians = remDeltaH;
    arc.totalDeltaHourAngleRadians = totalDeltaH;
    return arc;
}

double computeCanonicalMacroStepQuantumSeconds(
    const PlanetaryOrbitConfiguration& /*configuration*/,
    double remainingSeconds
) noexcept {
    if (remainingSeconds <= 0.0) {
        return 0.0;
    }
    if (remainingSeconds >= kCanonicalJulianMonthSeconds - 1.0e-3) {
        return std::min(remainingSeconds, kCanonicalJulianMonthSeconds);
    }
    if (remainingSeconds > kFullDaySeconds + 1.0e-3) {
        return kFullDaySeconds;
    }
    if (remainingSeconds > kQuarterDaySeconds + 1.0e-3) {
        return kQuarterDaySeconds;
    }
    return remainingSeconds;
}

double computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
    const math::Vector3Double& unitSurfaceNormal,
    const math::Vector3Double& sunDirectionUnit,
    double solarConstantWattsPerSquareMeter,
    double surfaceAlbedo
) noexcept {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double absorptivity = std::clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    const double cosineZenith = std::max(0.0, math::computeDotProduct(unitSurfaceNormal, sunDirectionUnit));
    return absorptivity * solarConstantWattsPerSquareMeter * cosineZenith;
}

double computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
    double latitudeSine,
    double solarDeclinationRadians,
    double solarConstantWattsPerSquareMeter,
    double surfaceAlbedo
) noexcept {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double absorptivity = std::clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    const double sinLat = std::clamp(latitudeSine, -1.0, 1.0);
    const double cosLat = std::sqrt(std::max(0.0, 1.0 - sinLat * sinLat));
    const double sinDec = std::sin(solarDeclinationRadians);
    const double cosDec = std::cos(solarDeclinationRadians);

    const double denominator = cosLat * cosDec;
    double sunsetHourAngleRadians = 0.0;
    if (denominator <= 1.0e-12) {
        sunsetHourAngleRadians = (sinLat * sinDec >= 0.0) ? std::numbers::pi : 0.0;
    } else {
        const double cosH0 = std::clamp(-(sinLat * sinDec) / denominator, -1.0, 1.0);
        sunsetHourAngleRadians = std::acos(cosH0);
    }

    const double dailyMeanCosineZenith =
        (sunsetHourAngleRadians * sinLat * sinDec + cosLat * cosDec * std::sin(sunsetHourAngleRadians)) /
        std::numbers::pi;
    return absorptivity * solarConstantWattsPerSquareMeter * std::max(0.0, dailyMeanCosineZenith);
}

double computeIntervalIncidentSolarFluxWattsPerSquareMeter(
    const PlanetaryOrbitConfiguration& configuration,
    const math::Vector3Double& unitSurfaceNormal,
    double startElapsedSeconds,
    double deltaSeconds
) noexcept {
    if (!configuration.enableSolarInsolation || deltaSeconds <= 0.0) {
        return 0.0;
    }

    // Integrate exact continuous phase-aware sunlit arcs across sub-segments (<= 6 h for sub-day/day accuracy,
    // or <= 1/12 orbital year for seasonal fidelity) with zero threshold discontinuity at 300 s (#80).
    const double maxSegmentSeconds =
        (deltaSeconds <= kFullDaySeconds + 1.0e-3)
            ? kQuarterDaySeconds
            : (std::max(configuration.orbitalPeriodSeconds, kFullDaySeconds) / 12.0);
    const int segmentCount =
        std::clamp(static_cast<int>(std::ceil(deltaSeconds / maxSegmentSeconds)), 1, 144);
    const double segmentDelta = deltaSeconds / static_cast<double>(segmentCount);

    double weightedFluxSum = 0.0;
    for (int seg = 0; seg < segmentCount; ++seg) {
        const double segStart = startElapsedSeconds + static_cast<double>(seg) * segmentDelta;
        const SolarIntervalArcParameters arc = computeSolarIntervalArcParameters(configuration, segStart, segmentDelta);
        weightedFluxSum += arc.solarConstantWattsPerSquareMeter *
                           evaluateContinuousArcMeanCosineZenith(unitSurfaceNormal, arc);
    }
    return weightedFluxSum / static_cast<double>(segmentCount);
}

double computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
    const PlanetaryOrbitConfiguration& configuration,
    const math::Vector3Double& unitSurfaceNormal,
    double startElapsedSeconds,
    double deltaSeconds,
    double surfaceAlbedo
) noexcept {
    if (!configuration.enableSolarInsolation || deltaSeconds <= 0.0) {
        return 0.0;
    }
    const double absorptivity = std::clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    return absorptivity *
           computeIntervalIncidentSolarFluxWattsPerSquareMeter(configuration, unitSurfaceNormal, startElapsedSeconds, deltaSeconds);
}

} // namespace derivean::simulation::astronomy
