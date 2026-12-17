// Cohesive Earth-Moon tidal spin, double-synchronous lock ceiling, and 106-bit phase integrator (313 lines).
#include "astronomy/fn/TidalSpin.hpp"

#include "astronomy/fn/DoubleDoubleAstronomyMath.hpp"
#include "astronomy/schema/TidalSpinRates.hpp"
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

struct UpperSynchronousLock {
    bool exists = false;
    DoubleDoubleValue lockRoot = kOne;
    DoubleDoubleValue lockPower = kOne;
};

// Solves the unique upper double-synchronous tidal lock root r_lock > r_peak where Omega_free(r) == n_moon(r).
// Once reached, orbital recession halts (da/dt = 0) so total planar angular momentum stays strictly conserved.
UpperSynchronousLock findUpperSynchronousLock(const TidalSpinRates& rates) noexcept {
    if (compareDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond, kZero) <= 0 ||
        compareDoubleDouble(rates.presentLunarRadiansPerSecond, kZero) <= 0) {
        return {};
    }
    const auto peakRoot = computeSquareRootDoubleDouble(computeSquareRootDoubleDouble(
        divideDoubleDouble(multiplyDoubleDouble(makeDoubleDouble(3.0), rates.presentLunarRadiansPerSecond),
                           rates.orbitalAngularMomentumScaleRadiansPerSecond)));
    if (isSynchronous(rates, peakRoot)) {
        return {};
    }
    const double zeroFreeRoot = 1.0 + std::max(0.0, toDoubleValue(rates.presentSiderealRadiansPerSecond)) /
                                          toDoubleValue(rates.orbitalAngularMomentumScaleRadiansPerSecond);
    auto upperBracket = makeDoubleDouble(std::max(toDoubleValue(peakRoot) * 1.5, zeroFreeRoot + 1.0));
    while (!isSynchronous(rates, upperBracket)) {
        upperBracket = multiplyDoubleDouble(upperBracket, makeDoubleDouble(2.0));
    }
    auto root = findSynchronousTransition(rates, peakRoot, upperBracket, false);
    // Polish to full 106-bit double-word accuracy so split intervals across the lock transition match to < 1e-15.
    for (int iteration = 0; iteration < 3; ++iteration) {
        const auto syncRate = computeSynchronousSpinRate(rates, root);
        const auto residual = subtractDoubleDouble(computeFreeSpinRate(rates, root), syncRate);
        const auto derivative =
            subtractDoubleDouble(divideDoubleDouble(multiplyDoubleDouble(makeDoubleDouble(3.0), syncRate), root),
                                 rates.orbitalAngularMomentumScaleRadiansPerSecond);
        if (compareDoubleDouble(derivative, kZero) == 0) {
            break;
        }
        root = clampDoubleDouble(subtractDoubleDouble(root, divideDoubleDouble(residual, derivative)), peakRoot,
                                 upperBracket);
    }
    return {true, root, computeIntegerPowerThirteenDoubleDouble(root)};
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
    const auto totalMass = maximumDoubleDouble(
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

DoubleDoubleValue computeClampedDistanceRoot(const DoubleDoubleValue& rawPower,
                                             const UpperSynchronousLock& upperLock) noexcept {
    if (upperLock.exists && compareDoubleDouble(rawPower, upperLock.lockPower) >= 0) {
        return upperLock.lockRoot;
    }
    return computeThirteenthRootDoubleDouble(maximumDoubleDouble(rawPower, kMinimumNormalizedDistancePower));
}

DoubleDoubleValue computeEffectiveSpinRate(const TidalSpinRates& rates, const DoubleDoubleValue& clampedRoot,
                                           const DoubleDoubleValue& rawPower,
                                           const UpperSynchronousLock& upperLock) noexcept {
    if (upperLock.exists && compareDoubleDouble(rawPower, upperLock.lockPower) >= 0) {
        return computeSynchronousSpinRate(rates, upperLock.lockRoot);
    }
    return maximumDoubleDouble(computeFreeSpinRate(rates, clampedRoot), computeSynchronousSpinRate(rates, clampedRoot));
}

} // namespace

TidalSpinInstantStateDoubleDouble evaluateTidalSpinStateDoubleDouble(
    const PlanetaryOrbitConfiguration& configuration, const DoubleDoubleValue& geologicalAgeSeconds) noexcept {
    const double presentDistanceMeters = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const auto presentDistance = makeDoubleDouble(presentDistanceMeters);
    if (!configuration.enableTidalSpinEvolution) {
        return {
            makeDoubleDouble(configuration.presentEarthMoonDistanceMeters),
            makeDoubleDouble(configuration.presentSiderealAngularVelocityRadiansPerSecond),
        };
    }
    const auto clampedAge = maximumDoubleDouble(geologicalAgeSeconds, kZero);
    const auto initialDistance =
        makeDoubleDouble(std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, presentDistanceMeters));
    const auto initialPower = computeIntegerPowerThirteenDoubleDouble(
        computeSquareRootDoubleDouble(divideDoubleDouble(initialDistance, presentDistance)));
    const auto powerIncreasePerSecond =
        divideDoubleDouble(subtractDoubleDouble(kOne, initialPower),
                           makeDoubleDouble(std::max(configuration.tidalCalibrationHorizonSeconds, 1.0)));
    const auto rawPower = addDoubleDouble(initialPower, multiplyDoubleDouble(clampedAge, powerIncreasePerSecond));
    const auto rates = makeTidalSpinRates(configuration, presentDistance);
    const auto upperLock = findUpperSynchronousLock(rates);
    const auto root = computeClampedDistanceRoot(rawPower, upperLock);
    const auto distance = multiplyDoubleDouble(presentDistance, multiplyDoubleDouble(root, root));
    const auto spinRate = computeEffectiveSpinRate(rates, root, rawPower, upperLock);
    return {distance, spinRate};
}

void evaluateTidalSpinAndPhase(const PlanetaryOrbitConfiguration& configuration,
                               const DoubleDoubleValue& startAgeSeconds, const DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory) noexcept {
    const auto startAge = maximumDoubleDouble(startAgeSeconds, kZero);
    const auto duration = maximumDoubleDouble(signedDurationSeconds, negateDoubleDouble(startAge));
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
    const auto rates = makeTidalSpinRates(configuration, presentDistance);
    const auto upperLock = findUpperSynchronousLock(rates);
    const auto endRoot = computeClampedDistanceRoot(endPower, upperLock);
    const auto finalRate = computeEffectiveSpinRate(rates, endRoot, endPower, upperLock);
    earthMoonDistanceMeters =
        toDoubleValue(multiplyDoubleDouble(presentDistance, multiplyDoubleDouble(endRoot, endRoot)));
    spinAngularVelocityRadiansPerSecond = toDoubleValue(finalRate);

    const bool backwards = compareDoubleDouble(duration, kZero) < 0;
    const auto lowerPower = backwards ? endPower : startPower;
    const auto upperPower = backwards ? startPower : endPower;
    const auto forwardDuration = backwards ? negateDoubleDouble(duration) : duration;
    const bool entirelyBelowFloor = compareDoubleDouble(upperPower, kMinimumNormalizedDistancePower) <= 0;
    const bool entirelyLocked = upperLock.exists && compareDoubleDouble(lowerPower, upperLock.lockPower) >= 0;
    if (entirelyBelowFloor || entirelyLocked || compareDoubleDouble(powerIncreasePerSecond, kZero) == 0 ||
        compareDoubleDouble(forwardDuration, kZero) == 0) {
        integratedSpinAngleRadians = multiplyDoubleDouble(finalRate, duration);
        if (lunarTrajectory) {
            *lunarTrajectory = evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, endRoot, endRoot,
                                                            forwardDuration, kZero, backwards);
        }
        return;
    }

    const auto clampedLowerRoot = computeClampedDistanceRoot(lowerPower, upperLock);
    const auto clampedUpperRoot = computeClampedDistanceRoot(upperPower, upperLock);
    auto floorDuration = kZero;
    auto floorAngle = kZero;
    if (compareDoubleDouble(lowerPower, kMinimumNormalizedDistancePower) < 0) {
        floorDuration = minimumDoubleDouble(
            forwardDuration, divideDoubleDouble(subtractDoubleDouble(kMinimumNormalizedDistancePower, lowerPower),
                                                powerIncreasePerSecond));
        floorAngle = multiplyDoubleDouble(computeEffectiveSpinRate(rates, clampedLowerRoot, lowerPower, upperLock),
                                          floorDuration);
    }

    auto lockedDuration = kZero;
    auto lockedAngle = kZero;
    if (upperLock.exists && compareDoubleDouble(upperPower, upperLock.lockPower) > 0) {
        const auto remainingAfterFloor = subtractDoubleDouble(forwardDuration, floorDuration);
        lockedDuration = minimumDoubleDouble(
            remainingAfterFloor,
            divideDoubleDouble(subtractDoubleDouble(upperPower, upperLock.lockPower), powerIncreasePerSecond));
        lockedAngle = multiplyDoubleDouble(computeSynchronousSpinRate(rates, upperLock.lockRoot), lockedDuration);
    }

    const auto varyingDuration = maximumDoubleDouble(
        kZero, subtractDoubleDouble(subtractDoubleDouble(forwardDuration, floorDuration), lockedDuration));
    if (lunarTrajectory) {
        *lunarTrajectory =
            evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, clampedLowerRoot, clampedUpperRoot,
                                         floorDuration, varyingDuration, backwards, lockedDuration);
    }
    const auto varyingAngle =
        compareDoubleDouble(varyingDuration, kZero) > 0
            ? integrateVaryingSpin(rates, clampedLowerRoot, clampedUpperRoot, powerIncreasePerSecond, varyingDuration)
            : kZero;
    const auto forwardAngle = addDoubleDouble(addDoubleDouble(floorAngle, varyingAngle), lockedAngle);
    integratedSpinAngleRadians = backwards ? negateDoubleDouble(forwardAngle) : forwardAngle;
}

} // namespace derivean::simulation::astronomy
