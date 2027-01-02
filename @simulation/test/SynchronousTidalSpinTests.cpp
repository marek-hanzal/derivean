#include "SimulationTestSupport.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "tidal-orbit/fn/EvaluateTidalDissipation.hpp"
#include "tidal-orbit/fn/TidalSpinBranchMath.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runSynchronousTidalSpinTests() {
    int failureCount = 0;
    using astronomy::evaluatePlanetaryAstronomy;
    using astronomy::evaluateTidalDissipation;
    constexpr double gravitationalConstant = 6.67430e-11;
    constexpr double twoPi = 2.0 * std::numbers::pi;

    const auto totalAngularMomentum = [&](const astronomy::PlanetaryOrbitConfiguration& config,
                                          const astronomy::PlanetaryAstronomyState& state) noexcept {
        const double totalMass = config.earthMassKilograms + config.moonMassKilograms;
        const double reducedMass = config.earthMassKilograms * (config.moonMassKilograms / totalMass);
        return config.earthMomentOfInertiaKilogramMetersSquared * state.spinAngularVelocityRadiansPerSecond +
               reducedMass * std::sqrt(gravitationalConstant * totalMass * state.earthMoonDistanceMeters);
    };

    // 1. Default Earth-Moon system far past double-synchronous lock (~55 Gyr): distance stops growing at a_lock,
    // spin locks to n_moon(a_lock), total angular momentum is strictly conserved (< 1e-13), and dissipation == 0.
    {
        const auto earthMoon = astronomy::makeInitialOrbitConfiguration();
        const auto startState = evaluatePlanetaryAstronomy(earthMoon, 0.0);
        const auto presentState = evaluatePlanetaryAstronomy(earthMoon, earthMoon.tidalCalibrationHorizonSeconds);
        const double lockEpochA = 40.0 * earthMoon.tidalCalibrationHorizonSeconds;
        const double lockEpochB = 80.0 * earthMoon.tidalCalibrationHorizonSeconds;
        const auto lockedA = evaluatePlanetaryAstronomy(earthMoon, lockEpochA);
        const auto lockedB = evaluatePlanetaryAstronomy(earthMoon, lockEpochB);

        const double initialAngularMomentum = totalAngularMomentum(earthMoon, startState);
        const double presentAngularMomentum = totalAngularMomentum(earthMoon, presentState);
        const double lockedAngularMomentumA = totalAngularMomentum(earthMoon, lockedA);
        const double lockedAngularMomentumB = totalAngularMomentum(earthMoon, lockedB);
        requireSimulationNear(failureCount, "Angular momentum at present epoch", presentAngularMomentum,
                              initialAngularMomentum, 1.0e-13 * initialAngularMomentum, "kg m^2/s");
        requireSimulationNear(failureCount, "Angular momentum past synchronous lock (40x horizon)",
                              lockedAngularMomentumA, initialAngularMomentum, 1.0e-13 * initialAngularMomentum,
                              "kg m^2/s");
        requireSimulationNear(failureCount, "Angular momentum far past synchronous lock (80x horizon)",
                              lockedAngularMomentumB, initialAngularMomentum, 1.0e-13 * initialAngularMomentum,
                              "kg m^2/s");
        requireSimulationNear(failureCount, "Earth-Moon distance freezes identically past synchronous lock",
                              lockedB.earthMoonDistanceMeters, lockedA.earthMoonDistanceMeters, 1.0e-9, "m");
        requireSimulationNear(failureCount, "Earth spin freezes identically past synchronous lock",
                              lockedB.spinAngularVelocityRadiansPerSecond, lockedA.spinAngularVelocityRadiansPerSecond,
                              1.0e-18, "rad/s");
        const double totalMass = earthMoon.earthMassKilograms + earthMoon.moonMassKilograms;
        const double lockedLunarRate =
            std::sqrt(gravitationalConstant * totalMass / std::pow(lockedA.earthMoonDistanceMeters, 3));
        requireSimulationNear(failureCount, "Locked Earth spin equals lunar mean motion",
                              lockedA.spinAngularVelocityRadiansPerSecond, lockedLunarRate, 1.0e-14 * lockedLunarRate,
                              "rad/s");

        // Exact tidal dissipation energy matches mechanical spin+orbit energy loss, sums additively, and is 0 in lock.
        const auto fullDissipation = evaluateTidalDissipation(earthMoon, 0.0, earthMoon.tidalCalibrationHorizonSeconds);
        const double manualRotationalLoss =
            0.5 * earthMoon.earthMomentOfInertiaKilogramMetersSquared *
            (startState.spinAngularVelocityRadiansPerSecond * startState.spinAngularVelocityRadiansPerSecond -
             presentState.spinAngularVelocityRadiansPerSecond * presentState.spinAngularVelocityRadiansPerSecond);
        const double manualOrbitalGain =
            0.5 * gravitationalConstant * earthMoon.earthMassKilograms * earthMoon.moonMassKilograms *
            (1.0 / startState.earthMoonDistanceMeters - 1.0 / presentState.earthMoonDistanceMeters);
        const double manualDissipation = manualRotationalLoss - manualOrbitalGain;
        requireSimulationNear(failureCount, "Earth-Moon tidal dissipation matches spin-orbit energy loss",
                              fullDissipation.dissipatedEnergyJoules, manualDissipation, 1.0e-12 * manualDissipation,
                              "J");
        requireSimulationCondition(failureCount,
                                   fullDissipation.dissipatedEnergyJoules > 3.5e30 &&
                                       fullDissipation.dissipatedEnergyJoules < 4.2e30,
                                   "Total 4.568 Gyr Earth-Moon tidal dissipation lies near 3.82e30 J");

        const double splitSeconds = 1'000'000.0 * chronology::secondsPerJulianYear;
        const auto firstMillion = evaluateTidalDissipation(earthMoon, 0.0, splitSeconds);
        const auto remaining =
            evaluateTidalDissipation(earthMoon, splitSeconds, earthMoon.tidalCalibrationHorizonSeconds - splitSeconds);
        requireSimulationNear(failureCount, "Tidal dissipation additivity across 1 Myr split",
                              firstMillion.dissipatedEnergyJoules + remaining.dissipatedEnergyJoules,
                              fullDissipation.dissipatedEnergyJoules, 1.0e-13 * fullDissipation.dissipatedEnergyJoules,
                              "J");
        const auto lockedDissipation = evaluateTidalDissipation(earthMoon, lockEpochA, lockEpochB - lockEpochA);
        requireSimulationCondition(failureCount, lockedDissipation.dissipatedEnergyJoules == 0.0,
                                   "Zero tidal dissipation once Earth-Moon reaches double-synchronous lock");
    }

    // 2. Analytic crossing test: raw rate n(1)(15 - 14r) crosses n(1)/r^3 at r = 1/2 (lower) and r = 1 (upper lock).
    // From r = 0.375 -> 1.0 it traverses lower sync + free spin, then locks at r = 1.0 through t(1.125).
    astronomy::PlanetaryOrbitConfiguration transitioning{};
    transitioning.fixedSolarOrbit = astronomy::SolarOrbitElements{};
    transitioning.initialEarthMoonDistanceMeters = 1.0e6;
    transitioning.tidalCalibrationHorizonSeconds = 1.0e9;
    const double totalMass = transitioning.earthMassKilograms + transitioning.moonMassKilograms;
    const double presentDistance = transitioning.presentEarthMoonDistanceMeters;
    const double presentLunarRate = std::sqrt(gravitationalConstant * totalMass / std::pow(presentDistance, 3));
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
    const double lockedTailDuration = ageAtRoot(endRoot) - ageAtRoot(1.0);
    const auto synchronousPrimitive = [&](double distanceRoot) {
        return presentLunarRate * 1.3 * std::pow(distanceRoot, 10) / transitionPowerPerSecond;
    };
    const auto rawPrimitive = [&](double distanceRoot) {
        return presentLunarRate * (15.0 * std::pow(distanceRoot, 13) - 13.0 * std::pow(distanceRoot, 14)) /
               transitionPowerPerSecond;
    };
    const double transitionExpected = synchronousPrimitive(0.5) - synchronousPrimitive(startRoot) + rawPrimitive(1.0) -
                                      rawPrimitive(0.5) + presentLunarRate * lockedTailDuration;
    const auto transitionState = evaluatePlanetaryAstronomy(transitioning, transitionDuration);
    const double middleSeconds = ageAtRoot(0.75) - transitioning.initialEpochAgeSeconds;
    auto afterMiddleConfiguration = transitioning;
    afterMiddleConfiguration.initialEpochAgeSeconds = transitioning.initialEpochAgeSeconds + middleSeconds;
    const double transitionComposed =
        evaluatePlanetaryAstronomy(transitioning, middleSeconds).integratedSpinAngleRadians +
        evaluatePlanetaryAstronomy(afterMiddleConfiguration, transitionDuration - middleSeconds)
            .integratedSpinAngleRadians;
    requireSimulationNear(failureCount, "Upper-lock crossing, one step", transitionState.integratedSpinAngleRadians,
                          transitionExpected, transitionExpected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "Upper-lock crossing, split", transitionComposed, transitionExpected,
                          transitionExpected * 2.0e-14, "rad");
    requireSimulationNear(failureCount, "Upper-lock crossing, wrapped phase",
                          transitionState.wrappedIntegratedSpinAngleRadians, std::remainder(transitionExpected, twoPi),
                          1.0e-10, "rad");
    requireSimulationNear(failureCount, "Upper-lock distance pinned to r = 1", transitionState.earthMoonDistanceMeters,
                          presentDistance, 1.0e-6, "m");
    requireSimulationNear(failureCount, "Upper-lock spin pinned to n(1)",
                          transitionState.spinAngularVelocityRadiansPerSecond, presentLunarRate,
                          1.0e-14 * presentLunarRate, "rad/s");

    // 3. Lower distance floor gives a constant synchronous rate, followed by the same lunar primitive.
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

    // 4. Degenerate and extreme TidalSpinRates terminate cleanly without hanging or returning non-finite locks.
    {
        const double quietNotANumber = std::numeric_limits<double>::quiet_NaN();
        const double positiveInfinity = std::numeric_limits<double>::infinity();
        const astronomy::TidalSpinRates degenerateCases[]{
            {doubleDouble::makeDoubleDouble(1.0e-4), doubleDouble::makeDoubleDouble(0.0),
             doubleDouble::makeDoubleDouble(1.0e-6)},
            {doubleDouble::makeDoubleDouble(1.0e-4), doubleDouble::makeDoubleDouble(1.0e-5),
             doubleDouble::makeDoubleDouble(0.0)},
            {doubleDouble::makeDoubleDouble(quietNotANumber), doubleDouble::makeDoubleDouble(1.0e-5),
             doubleDouble::makeDoubleDouble(1.0e-6)},
            {doubleDouble::makeDoubleDouble(positiveInfinity), doubleDouble::makeDoubleDouble(1.0e-5),
             doubleDouble::makeDoubleDouble(1.0e-6)},
            {doubleDouble::makeDoubleDouble(1.0e305), doubleDouble::makeDoubleDouble(1.0e-20),
             doubleDouble::makeDoubleDouble(1.0e-5)},
            {doubleDouble::makeDoubleDouble(1.0e150), doubleDouble::makeDoubleDouble(1.0),
             doubleDouble::makeDoubleDouble(1.0e-10)},
        };
        bool allDegenerateReturnedNoLock = true;
        for (const auto& rates : degenerateCases) {
            const auto lock = astronomy::detail::findUpperSynchronousLock(rates);
            if (lock.exists) {
                allDegenerateReturnedNoLock = false;
            }
        }
        requireSimulationCondition(
            failureCount, allDegenerateReturnedNoLock,
            "findUpperSynchronousLock terminates cleanly and returns empty lock on degenerate or extreme rates");
    }

    return failureCount;
}

} // namespace derivean::simulation::test
