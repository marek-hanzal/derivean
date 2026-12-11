#include "AstronomyTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runAstronomyOrbitalAndTidalSpinTests() {
    int failureCount = 0;

    // 1. Continuous Darwin-Goldreich-Soter / Farhat (2022) tidal spin-down & angular momentum conservation.
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const auto yearZeroState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0);
        const auto fiveHundredMillionYearsState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 500.0e6 * testSecondsPerSiderealYear);
        const auto twoPointFiveBillionYearsState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 2.5e9 * testSecondsPerSiderealYear);
        const auto presentState = astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, orbitConfiguration.tidalCalibrationHorizonSeconds);

        const double totalMass = orbitConfiguration.earthMassKilograms + orbitConfiguration.moonMassKilograms;
        const double reducedMass =
            (orbitConfiguration.earthMassKilograms * orbitConfiguration.moonMassKilograms) / totalMass;
        const auto computeTotalAngularMomentum = [&](const astronomy::PlanetaryAstronomyState& state) {
            return orbitConfiguration.earthMomentOfInertiaKilogramMetersSquared *
                       state.spinAngularVelocityRadiansPerSecond +
                   reducedMass * std::sqrt(testGravitationalConstant * totalMass * state.earthMoonDistanceMeters);
        };
        const double initialAngularMomentum = computeTotalAngularMomentum(yearZeroState);
        const double midEpochAngularMomentum = computeTotalAngularMomentum(fiveHundredMillionYearsState);
        const double presentAngularMomentum = computeTotalAngularMomentum(presentState);
        const double angularMomentumDrift = std::max(std::abs(midEpochAngularMomentum - initialAngularMomentum),
                                                     std::abs(presentAngularMomentum - initialAngularMomentum)) /
                                            initialAngularMomentum;

        const auto frameStepState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 1.0 / 60.0);
        const double phaseDerivativeError = std::abs(frameStepState.integratedSpinAngleRadians * 60.0 -
                                                     yearZeroState.spinAngularVelocityRadiansPerSecond) /
                                            yearZeroState.spinAngularVelocityRadiansPerSecond;

        astronomy::PlanetaryOrbitConfiguration shiftedConfiguration = orbitConfiguration;
        shiftedConfiguration.initialEpochAgeSeconds = 100.0e6 * testSecondsPerSiderealYear;
        const auto firstHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 100.0e6 * testSecondsPerSiderealYear);
        const auto secondHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(shiftedConfiguration, 100.0e6 * testSecondsPerSiderealYear);
        const auto fullTwoHundredMillionState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 200.0e6 * testSecondsPerSiderealYear);
        const double phaseSemigroupError = std::abs((firstHundredMillionState.integratedSpinAngleRadians +
                                                     secondHundredMillionState.integratedSpinAngleRadians) -
                                                    fullTwoHundredMillionState.integratedSpinAngleRadians) /
                                           fullTwoHundredMillionState.integratedSpinAngleRadians;

        const double yearZeroDayHours = yearZeroState.solarDaySeconds / 3600.0;
        const double fiveHundredMillionDayHours = fiveHundredMillionYearsState.solarDaySeconds / 3600.0;
        const double twoPointFiveBillionDayHours = twoPointFiveBillionYearsState.solarDaySeconds / 3600.0;
        const double presentDayHours = presentState.solarDaySeconds / 3600.0;

        requireSimulationCondition(
            failureCount,
            yearZeroDayHours > 4.5 && yearZeroDayHours < 6.0 && yearZeroDayHours < fiveHundredMillionDayHours &&
                fiveHundredMillionDayHours < twoPointFiveBillionDayHours &&
                twoPointFiveBillionDayHours < presentDayHours && std::abs(presentDayHours - 24.0) < 0.01 &&
                angularMomentumDrift < 1.0e-13 && phaseDerivativeError < 1.0e-10 && phaseSemigroupError < 1.0e-12,
            "Slice 3: Continuous tidal spin-down slows smoothly (~5.18 h -> 24.00 h) while conserving Earth-Moon L to "
            "< 1e-13");
    }

    // 2. Gough (1981) Faint Young Sun, Berger (1978) axial obliquity solstices/equinoxes & East-to-West Sun motion.
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const auto hadeanState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.0);
        const auto modernState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, orbitConfiguration.solarMainSequenceAgeSeconds);
        const auto juneSolsticeState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.25 * orbitConfiguration.orbitalPeriodSeconds);
        const auto autumnEquinoxState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.5 * orbitConfiguration.orbitalPeriodSeconds);
        const auto decemberSolsticeState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.75 * orbitConfiguration.orbitalPeriodSeconds);

        const math::Vector3Double northPoleNormal{0.0, 1.0, 0.0};
        const math::Vector3Double southPoleNormal{0.0, -1.0, 0.0};
        const double expectedSineObliquity = std::sin(orbitConfiguration.axialObliquityRadians);
        const double northPoleJuneCosineZenith =
            math::computeDotProduct(northPoleNormal, juneSolsticeState.sunDirectionUnit);
        const double southPoleJuneCosineZenith =
            math::computeDotProduct(southPoleNormal, juneSolsticeState.sunDirectionUnit);
        const auto quarterDayState =
            astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, 0.25 * hadeanState.solarDaySeconds);

        requireSimulationCondition(failureCount,
                                   std::abs(hadeanState.solarConstantWattsPerSquareMeter - 1361.0 / 1.4) < 0.1 &&
                                       std::abs(modernState.solarConstantWattsPerSquareMeter - 1361.0) < 0.1 &&
                                       std::abs(hadeanState.solarDeclinationRadians) < 1.0e-12 &&
                                       std::abs(autumnEquinoxState.solarDeclinationRadians) < 1.0e-12 &&
                                       std::abs(juneSolsticeState.solarDeclinationRadians -
                                                orbitConfiguration.axialObliquityRadians) < 1.0e-9 &&
                                       std::abs(decemberSolsticeState.solarDeclinationRadians +
                                                orbitConfiguration.axialObliquityRadians) < 1.0e-9 &&
                                       std::abs(northPoleJuneCosineZenith - expectedSineObliquity) < 1.0e-12 &&
                                       std::abs(southPoleJuneCosineZenith + expectedSineObliquity) < 1.0e-12 &&
                                       quarterDayState.sunDirectionUnit.coordinateZ > 0.9,
                                   "Slice 3: Faint Young Sun (~972 -> 1361 W/m^2), solstice/equinox axial obliquity "
                                   "geometry, and East-to-West Sun motion");
    }

    // 3. Right ascension & octant day/night terminator geometry (#82).
    {
        const astronomy::PlanetaryOrbitConfiguration orbitConfiguration{};
        const double octantTimeSeconds = orbitConfiguration.orbitalPeriodSeconds * 0.125;
        const auto octantState = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, octantTimeSeconds);

        const double expectedOrbitalLongitude = std::numbers::pi * 0.25;
        const double expectedDeclination =
            std::asin(std::sin(orbitConfiguration.axialObliquityRadians) * std::sin(expectedOrbitalLongitude));
        const double expectedRightAscension =
            std::atan2(std::cos(orbitConfiguration.axialObliquityRadians) * std::sin(expectedOrbitalLongitude),
                       std::cos(expectedOrbitalLongitude));
        const double expectedSubsolarWest = orbitConfiguration.initialSpinPhaseRadians +
                                            octantState.integratedSpinAngleRadians - expectedRightAscension;
        const math::Vector3Double expectedSunDirection = math::normalizeVector(math::Vector3Double{
            std::cos(expectedDeclination) * std::cos(expectedSubsolarWest),
            std::sin(expectedDeclination),
            std::cos(expectedDeclination) * std::sin(expectedSubsolarWest),
        });
        const double angularErrorRadians = std::acos(
            std::clamp(math::computeDotProduct(octantState.sunDirectionUnit, expectedSunDirection), -1.0, 1.0));

        const double probeLongitudeEastRadians = 124.916941 * (std::numbers::pi / 180.0);
        const math::Vector3Double equatorialProbe{std::cos(probeLongitudeEastRadians), 0.0,
                                                  -std::sin(probeLongitudeEastRadians)};
        const double solarAltitudeDegrees =
            std::asin(std::clamp(math::computeDotProduct(equatorialProbe, octantState.sunDirectionUnit), -1.0, 1.0)) *
            (180.0 / std::numbers::pi);

        astronomy::PlanetaryOrbitConfiguration zeroTiltConfiguration = orbitConfiguration;
        zeroTiltConfiguration.axialObliquityRadians = 0.0;
        const auto zeroTiltState = astronomy::evaluatePlanetaryAstronomy(zeroTiltConfiguration, octantTimeSeconds);
        const double zeroTiltSubsolarWest = zeroTiltConfiguration.initialSpinPhaseRadians +
                                            zeroTiltState.integratedSpinAngleRadians - expectedOrbitalLongitude;
        const math::Vector3Double expectedZeroTiltSun{std::cos(zeroTiltSubsolarWest), 0.0,
                                                      std::sin(zeroTiltSubsolarWest)};
        const double zeroTiltErrorRadians = std::acos(
            std::clamp(math::computeDotProduct(zeroTiltState.sunDirectionUnit, expectedZeroTiltSun), -1.0, 1.0));

        requireSimulationCondition(failureCount,
                                   angularErrorRadians < 1.0e-12 &&
                                       std::abs(octantState.solarDeclinationRadians - expectedDeclination) < 1.0e-12 &&
                                       solarAltitudeDegrees > 1.15 && solarAltitudeDegrees < 1.22 &&
                                       zeroTiltErrorRadians < 1.0e-12,
                                   "#82: Tilted-orbit right ascension places octant subsolar longitude & 124.917E "
                                   "horizon crossing accurately");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
