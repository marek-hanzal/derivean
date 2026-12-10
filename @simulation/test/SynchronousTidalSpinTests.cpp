#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/solar/fn/ComputeSolarIntervalArc.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

int runSynchronousTidalSpinTests() {
    using astronomy::evaluatePlanetaryAstronomy;
    constexpr double gravitationalConstant = 6.67430e-11;
    constexpr double twoPi = 2.0 * std::numbers::pi;

    astronomy::PlanetaryOrbitConfiguration synchronous{};
    synchronous.initialEpochAgeSeconds = synchronous.tidalCalibrationHorizonSeconds;
    synchronous.presentSiderealAngularVelocityRadiansPerSecond = 1.0e-6;
    synchronous.axialObliquityRadians = 0.0;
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
    const double firstHalf = evaluatePlanetaryAstronomy(synchronous, duration / 2.0).integratedSpinAngleRadians;
    const auto secondHalfArc =
        astronomy::computeSolarIntervalArcParameters(synchronous, duration / 2.0, duration / 2.0);
    const double twoSteps =
        firstHalf + secondHalfArc.totalDeltaHourAngleRadians + secondHalfArc.deltaOrbitalLongitudeRadians;
    const bool synchronousValid =
        std::abs(oneStep - expected) < expected * 2.0e-14 && std::abs(twoSteps - expected) < expected * 2.0e-14;
    std::printf("%s: #187 synchronous phase, one step %.10e rad, two steps %.10e rad, analytic %.10e rad\n",
                synchronousValid ? "PASS" : "FAIL", oneStep, twoSteps, expected);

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
    const auto afterMiddleArc =
        astronomy::computeSolarIntervalArcParameters(transitioning, middleSeconds, transitionDuration - middleSeconds);
    const double transitionComposed =
        evaluatePlanetaryAstronomy(transitioning, middleSeconds).integratedSpinAngleRadians +
        afterMiddleArc.totalDeltaHourAngleRadians + afterMiddleArc.deltaOrbitalLongitudeRadians;
    const bool transitionValid =
        std::abs(transitionState.integratedSpinAngleRadians - transitionExpected) < transitionExpected * 2.0e-14 &&
        std::abs(transitionComposed - transitionExpected) < transitionExpected * 2.0e-14 &&
        std::abs(transitionState.wrappedIntegratedSpinAngleRadians - std::remainder(transitionExpected, twoPi)) <
            1.0e-10;
    std::printf("%s: #187 two crossings, one step %.10e rad, two steps %.10e rad, analytic %.10e rad\n",
                transitionValid ? "PASS" : "FAIL", transitionState.integratedSpinAngleRadians, transitionComposed,
                transitionExpected);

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
    const bool floorValid =
        std::abs(floorState.spinAngularVelocityRadiansPerSecond - floorRate) < floorRate * 2.0e-14 &&
        std::abs(floorState.integratedSpinAngleRadians - floorRate * floorEndAge / 2.0) < unclampedExpected * 2.0e-14 &&
        std::abs(unclampedState.integratedSpinAngleRadians - unclampedExpected) < unclampedExpected * 2.0e-14;
    std::printf("%s: #187 synchronous phase through the constant-distance floor, %.10e rad, analytic %.10e rad\n",
                floorValid ? "PASS" : "FAIL", unclampedState.integratedSpinAngleRadians, unclampedExpected);

    return static_cast<int>(!synchronousValid) + static_cast<int>(!transitionValid) + static_cast<int>(!floorValid);
}

} // namespace derivean::simulation::test
