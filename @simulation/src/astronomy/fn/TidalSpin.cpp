// 246 lines. Tidal rate, distance and phase share the calibrated orbit and two spin branches.
#include "astronomy/fn/TidalSpin.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/type/TidalSpinRates.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "tidal-orbit/fn/ComputeTidalDistanceRootPowerFactor.hpp"
#include "tidal-orbit/fn/EvaluateLunarTidalTrajectory.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::simulation::astronomy {

namespace {

constexpr auto kZero = makeDoubleDouble(0.0);
constexpr auto kOne = makeDoubleDouble(1.0);
constexpr auto kMinimumNormalizedDistancePower = makeDoubleDouble(1.0e-12);
constexpr auto kGravitationalConstantCubicMetersPerKilogramSecondSquared =
    makeDoubleDouble(gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared);

DoubleDoubleValue computeFreeSpinRate(const TidalSpinRates& rates, const DoubleDoubleValue& distanceRoot) noexcept {
    return addDoubleDouble(rates.presentSiderealRadiansPerSecond,
                           multiplyDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond,
                                                subtractDoubleDouble(kOne, distanceRoot)));
}

DoubleDoubleValue computeSynchronousSpinRate(const TidalSpinRates& rates,
                                             const DoubleDoubleValue& distanceRoot) noexcept {
    return divideDoubleDouble(rates.presentLunarRadiansPerSecond,
                              multiplyDoubleDouble(multiplyDoubleDouble(distanceRoot, distanceRoot), distanceRoot));
}

bool isSynchronous(const TidalSpinRates& rates, const DoubleDoubleValue& distanceRoot) noexcept {
    return compareDoubleDouble(computeFreeSpinRate(rates, distanceRoot),
                               computeSynchronousSpinRate(rates, distanceRoot)) < 0;
}

DoubleDoubleValue integrateSpinBranch(const TidalSpinRates& rates, const DoubleDoubleValue& startRoot,
                                      const DoubleDoubleValue& endRoot, const DoubleDoubleValue& durationSeconds,
                                      bool synchronous) noexcept {
    if (synchronous) {
        const auto meanRate = multiplyDoubleDouble(computeSynchronousSpinRate(rates, endRoot),
                                                   computeTidalDistanceRootPowerFactor(startRoot, endRoot, -3));
        return multiplyDoubleDouble(meanRate, durationSeconds);
    }
    const auto meanRoot = multiplyDoubleDouble(endRoot, computeTidalDistanceRootPowerFactor(startRoot, endRoot, 1));
    return multiplyDoubleDouble(computeFreeSpinRate(rates, meanRoot), durationSeconds);
}

DoubleDoubleValue findSynchronousTransition(const TidalSpinRates& rates, const DoubleDoubleValue& startRoot,
                                            const DoubleDoubleValue& endRoot, bool startsSynchronous) noexcept {
    // The branch rates agree at the crossing. Rounding the split to binary64 perturbs the integral
    // only to second order in the split error, while each segment is integrated in double-word precision.
    double lowerRoot = toDoubleValue(startRoot);
    double upperRoot = toDoubleValue(endRoot);
    double middleRoot = std::midpoint(lowerRoot, upperRoot);
    while (lowerRoot < middleRoot && middleRoot < upperRoot) {
        if (isSynchronous(rates, makeDoubleDouble(middleRoot)) == startsSynchronous) {
            lowerRoot = middleRoot;
        } else {
            upperRoot = middleRoot;
        }
        middleRoot = std::midpoint(lowerRoot, upperRoot);
    }
    return clampDoubleDouble(makeDoubleDouble(middleRoot), startRoot, endRoot);
}

DoubleDoubleValue durationBeforeRoot(const DoubleDoubleValue& startRoot, const DoubleDoubleValue& splitRoot,
                                     const DoubleDoubleValue& powerIncreasePerSecond,
                                     const DoubleDoubleValue& durationSeconds) noexcept {
    const auto powerIncrease = subtractDoubleDouble(computeIntegerPowerThirteenDoubleDouble(splitRoot),
                                                    computeIntegerPowerThirteenDoubleDouble(startRoot));
    return clampDoubleDouble(divideDoubleDouble(powerIncrease, powerIncreasePerSecond), kZero, durationSeconds);
}

DoubleDoubleValue integrateOneTransition(const TidalSpinRates& rates, const DoubleDoubleValue& startRoot,
                                         const DoubleDoubleValue& endRoot,
                                         const DoubleDoubleValue& powerIncreasePerSecond,
                                         const DoubleDoubleValue& durationSeconds, bool startsSynchronous) noexcept {
    const auto transitionRoot = findSynchronousTransition(rates, startRoot, endRoot, startsSynchronous);
    const auto firstDuration = durationBeforeRoot(startRoot, transitionRoot, powerIncreasePerSecond, durationSeconds);
    return addDoubleDouble(integrateSpinBranch(rates, startRoot, transitionRoot, firstDuration, startsSynchronous),
                           integrateSpinBranch(rates, transitionRoot, endRoot,
                                               subtractDoubleDouble(durationSeconds, firstDuration),
                                               !startsSynchronous));
}

DoubleDoubleValue integrateVaryingSpin(const TidalSpinRates& rates, const DoubleDoubleValue& startRoot,
                                       const DoubleDoubleValue& endRoot,
                                       const DoubleDoubleValue& powerIncreasePerSecond,
                                       const DoubleDoubleValue& durationSeconds) noexcept {
    // The free rate minus n(1)/r^3 is strictly concave. Both switches can be inside an interval
    // only if both ends are synchronous and its interior maximum is on the free-spin branch.
    const bool startsSynchronous = isSynchronous(rates, startRoot);
    const bool endsSynchronous = isSynchronous(rates, endRoot);
    if (startsSynchronous != endsSynchronous) {
        return integrateOneTransition(rates, startRoot, endRoot, powerIncreasePerSecond, durationSeconds,
                                      startsSynchronous);
    }
    if (startsSynchronous && compareDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond, kZero) > 0) {
        const auto peakRoot = computeSquareRootDoubleDouble(computeSquareRootDoubleDouble(
            divideDoubleDouble(multiplyDoubleDouble(makeDoubleDouble(3.0), rates.presentLunarRadiansPerSecond),
                               rates.orbitalAngularMomentumScaleRadiansPerSecond)));
        if (compareDoubleDouble(startRoot, peakRoot) < 0 && compareDoubleDouble(peakRoot, endRoot) < 0 &&
            !isSynchronous(rates, peakRoot)) {
            const auto firstDuration = durationBeforeRoot(startRoot, peakRoot, powerIncreasePerSecond, durationSeconds);
            return addDoubleDouble(
                integrateOneTransition(rates, startRoot, peakRoot, powerIncreasePerSecond, firstDuration, true),
                integrateOneTransition(rates, peakRoot, endRoot, powerIncreasePerSecond,
                                       subtractDoubleDouble(durationSeconds, firstDuration), false));
        }
    }
    return integrateSpinBranch(rates, startRoot, endRoot, durationSeconds, startsSynchronous);
}

TidalSpinRates makeTidalSpinRates(const PlanetaryOrbitConfiguration& configuration,
                                  const DoubleDoubleValue& presentDistance) noexcept {
    const auto totalMass = maxDoubleDouble(
        makeDoubleDoubleFromSum(configuration.earthMassKilograms, configuration.moonMassKilograms), kOne);
    const auto reducedMass = divideDoubleDouble(
        makeDoubleDoubleFromProduct(configuration.earthMassKilograms, configuration.moonMassKilograms), totalMass);
    const auto gravitationalParameter =
        multiplyDoubleDouble(kGravitationalConstantCubicMetersPerKilogramSecondSquared, totalMass);
    const auto distanceCubed =
        multiplyDoubleDouble(multiplyDoubleDouble(presentDistance, presentDistance), presentDistance);
    return TidalSpinRates{
        makeDoubleDouble(configuration.presentSiderealAngularVelocityRadiansPerSecond),
        divideDoubleDouble(multiplyDoubleDouble(reducedMass, computeSquareRootDoubleDouble(multiplyDoubleDouble(
                                                                 gravitationalParameter, presentDistance))),
                           makeDoubleDouble(std::max(configuration.earthMomentOfInertiaKilogramMetersSquared, 1.0))),
        computeSquareRootDoubleDouble(divideDoubleDouble(gravitationalParameter, distanceCubed)),
    };
}

} // namespace

void evaluateTidalSpinAndPhase(const PlanetaryOrbitConfiguration& configuration,
                               const DoubleDoubleValue& startAgeSeconds, const DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory) noexcept {
    const auto startAge = maxDoubleDouble(startAgeSeconds, kZero);
    const auto duration = maxDoubleDouble(signedDurationSeconds, negateDoubleDouble(startAge));
    const double presentDistanceMeters = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const auto presentDistance = makeDoubleDouble(presentDistanceMeters);
    if (!configuration.enableTidalSpinEvolution) {
        earthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters;
        spinAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond;
        integratedSpinAngleRadians =
            multiplyDoubleDouble(makeDoubleDouble(spinAngularVelocityRadiansPerSecond), duration);
        if (lunarTrajectory) {
            const auto lunarRate = makeTidalSpinRates(configuration, presentDistance).presentLunarRadiansPerSecond;
            *lunarTrajectory = {multiplyDoubleDouble(lunarRate, duration), duration, toDoubleValue(lunarRate)};
        }
        return;
    }

    const auto initialDistance =
        makeDoubleDouble(std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, presentDistanceMeters));
    const auto initialPower = computeIntegerPowerThirteenDoubleDouble(
        computeSquareRootDoubleDouble(divideDoubleDouble(initialDistance, presentDistance)));
    const auto powerIncreasePerSecond =
        divideDoubleDouble(subtractDoubleDouble(kOne, initialPower),
                           makeDoubleDouble(std::max(configuration.tidalCalibrationHorizonSeconds, 1.0)));
    const auto startPower = addDoubleDouble(initialPower, multiplyDoubleDouble(startAge, powerIncreasePerSecond));
    const auto endAge = addDoubleDouble(startAge, duration);
    const auto endPower = addDoubleDouble(initialPower, multiplyDoubleDouble(endAge, powerIncreasePerSecond));
    const auto endRoot = computeThirteenthRootDoubleDouble(maxDoubleDouble(endPower, kMinimumNormalizedDistancePower));
    const auto rates = makeTidalSpinRates(configuration, presentDistance);
    const auto finalRate =
        maxDoubleDouble(computeFreeSpinRate(rates, endRoot), computeSynchronousSpinRate(rates, endRoot));
    earthMoonDistanceMeters =
        toDoubleValue(multiplyDoubleDouble(presentDistance, multiplyDoubleDouble(endRoot, endRoot)));
    spinAngularVelocityRadiansPerSecond = toDoubleValue(finalRate);

    const bool backwards = compareDoubleDouble(duration, kZero) < 0;
    const auto lowerPower = backwards ? endPower : startPower;
    const auto upperPower = backwards ? startPower : endPower;
    const auto forwardDuration = backwards ? negateDoubleDouble(duration) : duration;
    const auto lowerRoot =
        backwards ? endRoot
                  : computeThirteenthRootDoubleDouble(maxDoubleDouble(startPower, kMinimumNormalizedDistancePower));
    if (compareDoubleDouble(upperPower, kMinimumNormalizedDistancePower) <= 0 ||
        compareDoubleDouble(powerIncreasePerSecond, kZero) == 0 || compareDoubleDouble(forwardDuration, kZero) == 0) {
        integratedSpinAngleRadians = multiplyDoubleDouble(finalRate, duration);
        if (lunarTrajectory) {
            *lunarTrajectory = evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, endRoot, endRoot,
                                                            forwardDuration, kZero, backwards);
        }
        return;
    }

    // The normalized distance floor holds both rates constant until the unbounded orbit reaches it.
    auto floorDuration = kZero;
    auto floorAngle = kZero;
    if (compareDoubleDouble(lowerPower, kMinimumNormalizedDistancePower) < 0) {
        floorDuration = minDoubleDouble(
            forwardDuration, divideDoubleDouble(subtractDoubleDouble(kMinimumNormalizedDistancePower, lowerPower),
                                                powerIncreasePerSecond));
        floorAngle = multiplyDoubleDouble(
            maxDoubleDouble(computeFreeSpinRate(rates, lowerRoot), computeSynchronousSpinRate(rates, lowerRoot)),
            floorDuration);
    }
    const auto upperRoot = backwards ? computeThirteenthRootDoubleDouble(upperPower) : endRoot;
    const auto varyingDuration = subtractDoubleDouble(forwardDuration, floorDuration);
    if (lunarTrajectory) {
        *lunarTrajectory = evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, lowerRoot, upperRoot,
                                                        floorDuration, varyingDuration, backwards);
    }
    const auto forwardAngle = addDoubleDouble(
        floorAngle, integrateVaryingSpin(rates, lowerRoot, upperRoot, powerIncreasePerSecond, varyingDuration));
    integratedSpinAngleRadians = backwards ? negateDoubleDouble(forwardAngle) : forwardAngle;
}

} // namespace derivean::simulation::astronomy
