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
constexpr double kInstantaneousInsolationCutoffSeconds = 300.0;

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
    const double cosObliquity = std::cos(configuration.axialObliquityRadians);
    const double sinLambda = std::sin(state.orbitalLongitudeRadians);
    const double cosLambda = std::cos(state.orbitalLongitudeRadians);
    const double sinDeclination = std::clamp(sinObliquity * sinLambda, -1.0, 1.0);
    const double cosDeclination = std::sqrt(std::max(0.0, 1.0 - sinDeclination * sinDeclination));
    state.solarDeclinationRadians = std::asin(sinDeclination);

    // USNO solar coordinates: smooth unwrapped equatorial right ascension alpha(lambda) on the tilted circular orbit.
    // alpha - lambda = atan2((cos(eps) - 1) * sin(lambda) * cos(lambda), cos^2(lambda) + cos(eps) * sin^2(lambda))
    // avoids 2*pi wraps over Gyr while matching atan2(cos(eps) * sin(lambda), cos(lambda)) identically (#82).
    const double rightAscensionReductionRadians = std::atan2(
        (cosObliquity - 1.0) * sinLambda * cosLambda,
        cosLambda * cosLambda + cosObliquity * sinLambda * sinLambda
    );
    const double rightAscensionRadians = state.orbitalLongitudeRadians + rightAscensionReductionRadians;

    // Planet rotates eastward (+Y right-hand spin => east = cross(+Y, n)); at (1,0,0), east is -Z and west is +Z.
    // Increasing subsolarWestAngle sweeps the subsolar point westward so the Sun rises in the East and sets in the West.
    const double subsolarWestAngle =
        configuration.initialSpinPhaseRadians + state.integratedSpinAngleRadians - rightAscensionRadians;
    state.sunDirectionUnit = math::normalizeVector(math::Vector3Double{
        cosDeclination * std::cos(subsolarWestAngle),
        sinDeclination,
        cosDeclination * std::sin(subsolarWestAngle),
    });
    return state;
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
    if (deltaSeconds <= kInstantaneousInsolationCutoffSeconds) {
        const PlanetaryAstronomyState midState =
            evaluatePlanetaryAstronomy(configuration, startElapsedSeconds + 0.5 * deltaSeconds);
        return computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
            unitSurfaceNormal, midState.sunDirectionUnit, midState.solarConstantWattsPerSquareMeter, surfaceAlbedo
        );
    }

    // 4-point Gauss-Legendre quadrature over the interval using Berger (1978) daily-mean insolation.
    // For multi-year jumps, evaluate one full orbital year of 12 seasonal midpoint samples at mid-interval S(t).
    const double latitudeSine = std::clamp(unitSurfaceNormal.coordinateY, -1.0, 1.0);
    const double orbitalPeriod = std::max(configuration.orbitalPeriodSeconds, 1.0);
    if (deltaSeconds >= orbitalPeriod) {
        const PlanetaryAstronomyState midState =
            evaluatePlanetaryAstronomy(configuration, startElapsedSeconds + 0.5 * deltaSeconds);
        constexpr int kSeasonalSamples = 12;
        double seasonalSum = 0.0;
        for (int sampleIndex = 0; sampleIndex < kSeasonalSamples; ++sampleIndex) {
            const double lambda = (static_cast<double>(sampleIndex) + 0.5) * (kTwoPi / static_cast<double>(kSeasonalSamples));
            const double decl = std::asin(std::clamp(std::sin(configuration.axialObliquityRadians) * std::sin(lambda), -1.0, 1.0));
            seasonalSum += computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
                latitudeSine, decl, midState.solarConstantWattsPerSquareMeter, surfaceAlbedo
            );
        }
        return seasonalSum / static_cast<double>(kSeasonalSamples);
    }

    constexpr std::array<double, 4> kGaussNodes = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    constexpr std::array<double, 4> kGaussWeights = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};

    double weightedFluxSum = 0.0;
    for (std::size_t idx = 0U; idx < kGaussNodes.size(); ++idx) {
        const double sampleTime = startElapsedSeconds + 0.5 * (1.0 + kGaussNodes[idx]) * deltaSeconds;
        const PlanetaryAstronomyState sampleState = evaluatePlanetaryAstronomy(configuration, sampleTime);
        weightedFluxSum += 0.5 * kGaussWeights[idx] * computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
            latitudeSine, sampleState.solarDeclinationRadians, sampleState.solarConstantWattsPerSquareMeter, surfaceAlbedo
        );
    }
    return weightedFluxSum;
}

} // namespace derivean::simulation::astronomy
