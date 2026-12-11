#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runSynchronousTidalSpinTests() {
    int failureCount = 0;
    using astronomy::evaluatePlanetaryAstronomy;
    constexpr double gravitationalConstant = 6.67430e-11;
    constexpr double twoPi = 2.0 * std::numbers::pi;

    astronomy::PlanetaryOrbitConfiguration synchronous{};
    synchronous.initialEpochAgeSeconds = synchronous.tidalCalibrationHorizonSeconds;
    synchronous.presentSiderealAngularVelocityRadiansPerSecond = 1.0e-6;
    synchronous.fixedSolarOrbit = astronomy::SolarOrbitElements{};
    const double totalMass = synchronous.earthMassKilograms + synchronous.moonMassKilograms;
    const double presentDistance = synchronous.presentEarthMoonDistanceMeters;
    const double presentLunarRate = std::sqrt(gravitationalConstant * totalMass / std::pow(presentDistance, 3));
    const double initialNormalizedPower = std::pow(synchronous.initialEarthMoonDistanceMeters / presentDistance, 6.5);
    const double duration = synchronous.tidalCalibrationHorizonSeconds;
    const double powerIncreasePerSecond = (1.0 - initialNormalizedPower) / duration;
    // At calibration age u = 1. Integrate n(u) = n(1) u^(-3/13) over the next calibration interval.
    const double expected = presentLunarRate * 1.3 *
                            (std::pow(1.0 + powerIncreasePerSecond * duration, 10.0 / 13.0) - 1.0) /
                            powerIncreasePerSecond;
    const double oneStep = evaluatePlanetaryAstronomy(synchronous, duration).integratedSpinAngleRadians;
    auto secondHalfConfiguration = synchronous;
    secondHalfConfiguration.initialEpochAgeSeconds = synchronous.initialEpochAgeSeconds + duration / 2.0;
    const double twoSteps =
        evaluatePlanetaryAstronomy(synchronous, duration / 2.0).integratedSpinAngleRadians +
        evaluatePlanetaryAstronomy(secondHalfConfiguration, duration / 2.0).integratedSpinAngleRadians;
    requireSimulationNear(failureCount, "Synchronous phase, one step", oneStep, expected, expected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "Synchronous phase, split", twoSteps, expected, expected * 2.0e-14, "rad");

    // In root coordinates r = sqrt(a/a_present), choose raw rate n(1)(15 - 14r).
    // It crosses the synchronous rate n(1)/r^3 at r = 1/2 and r = 1. Both ends are synchronous.
    auto transitioning = synchronous;
    transitioning.initialEarthMoonDistanceMeters = 1.0e6;
    transitioning.tidalCalibrationHorizonSeconds = 1.0e9;
    transitioning.presentSiderealAngularVelocityRadiansPerSecond = presentLunarRate;
    const double reducedMass = transitioning.earthMassKilograms * (transitioning.moonMassKilograms / totalMass);
    transitioning.earthMomentOfInertiaKilogramMetersSquared = reducedMass * presentDistance * presentDistance / 14.0;
    const double transitionInitialPower = std::pow(transitioning.initialEarthMoonDistanceMeters / presentDistance, 6.5);
    const double transitionPowerPerSecond =
        (1.0 - transitionInitialPower) / transitioning.tidalCalibrationHorizonSeconds;
    const auto ageAtRoot = [&](double distanceRoot) {
        return (std::pow(distanceRoot, 13) - transitionInitialPower) / transitionPowerPerSecond;
    };
    constexpr double startRoot = 0.375;
    constexpr double endRoot = 1.125;
    transitioning.initialEpochAgeSeconds = ageAtRoot(startRoot);
    const double transitionDuration = ageAtRoot(endRoot) - transitioning.initialEpochAgeSeconds;
    const auto synchronousPrimitive = [&](double distanceRoot) {
        return presentLunarRate * 1.3 * std::pow(distanceRoot, 10) / transitionPowerPerSecond;
    };
    const auto rawPrimitive = [&](double distanceRoot) {
        return presentLunarRate * (15.0 * std::pow(distanceRoot, 13) - 13.0 * std::pow(distanceRoot, 14)) /
               transitionPowerPerSecond;
    };
    const double transitionExpected = synchronousPrimitive(0.5) - synchronousPrimitive(startRoot) + rawPrimitive(1.0) -
                                      rawPrimitive(0.5) + synchronousPrimitive(endRoot) - synchronousPrimitive(1.0);
    const auto transitionState = evaluatePlanetaryAstronomy(transitioning, transitionDuration);
    const double middleSeconds = ageAtRoot(0.75) - transitioning.initialEpochAgeSeconds;
    auto afterMiddleConfiguration = transitioning;
    afterMiddleConfiguration.initialEpochAgeSeconds = transitioning.initialEpochAgeSeconds + middleSeconds;
    const double transitionComposed =
        evaluatePlanetaryAstronomy(transitioning, middleSeconds).integratedSpinAngleRadians +
        evaluatePlanetaryAstronomy(afterMiddleConfiguration, transitionDuration - middleSeconds)
            .integratedSpinAngleRadians;
    requireSimulationNear(failureCount, "Two crossings, one step", transitionState.integratedSpinAngleRadians,
                          transitionExpected, transitionExpected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "Two crossings, split", transitionComposed, transitionExpected,
                          transitionExpected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "Two crossings, wrapped phase",
                          transitionState.wrappedIntegratedSpinAngleRadians, std::remainder(transitionExpected, twoPi),
                          1.0e-10, "rad");

    // A clamped distance gives a constant synchronous rate, followed by the same lunar primitive.
    auto floorConfiguration = transitioning;
    floorConfiguration.initialEpochAgeSeconds = 0.0;
    constexpr double floorPower = 1.0e-12;
    const double floorEndAge = (floorPower - transitionInitialPower) / transitionPowerPerSecond;
    const double floorRate = presentLunarRate * std::pow(floorPower, -3.0 / 13.0);
    constexpr double floorTestEndRoot = 0.25;
    const auto floorState = evaluatePlanetaryAstronomy(floorConfiguration, floorEndAge / 2.0);
    const auto unclampedState = evaluatePlanetaryAstronomy(floorConfiguration, ageAtRoot(floorTestEndRoot));
    const double unclampedExpected = floorRate * floorEndAge + synchronousPrimitive(floorTestEndRoot) -
                                     synchronousPrimitive(std::pow(floorPower, 1.0 / 13.0));
    requireSimulationNear(failureCount, "At the distance floor", floorState.spinAngularVelocityRadiansPerSecond,
                          floorRate, floorRate * 2.0e-14, "rad/s");
    requireSimulationNear(failureCount, "Before leaving the distance floor", floorState.integratedSpinAngleRadians,
                          floorRate * floorEndAge / 2.0, unclampedExpected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "After leaving the distance floor", unclampedState.integratedSpinAngleRadians,
                          unclampedExpected, unclampedExpected * 2.0e-14, "rad");

    return failureCount;
}

} // namespace derivean::simulation::test
