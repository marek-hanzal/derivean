#include "tidal-orbit/fn/EvaluateTidalSpin.hpp"

#include "double-double/fn/DoubleDoubleOperations.hpp"
#include "tidal-orbit/fn/EvaluateLunarTidalTrajectory.hpp"
#include "tidal-orbit/fn/TidalSpinBranchMath.hpp"

#include <algorithm>

namespace derivean::simulation::astronomy {

TidalSpinInstantStateDoubleDouble evaluateTidalSpinStateDoubleDouble(
    const TidalSpinConfiguration& configuration, const doubleDouble::DoubleDoubleValue& geologicalAgeSeconds) noexcept {
    const double presentDistanceMeters = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const auto presentDistance = doubleDouble::makeDoubleDouble(presentDistanceMeters);
    if (!configuration.enableTidalSpinEvolution) {
        return {
            doubleDouble::makeDoubleDouble(configuration.presentEarthMoonDistanceMeters),
            doubleDouble::makeDoubleDouble(configuration.presentSiderealAngularVelocityRadiansPerSecond),
        };
    }
    const auto clampedAge = doubleDouble::maximumDoubleDouble(geologicalAgeSeconds, detail::zeroDoubleDouble);
    const auto initialDistance = doubleDouble::makeDoubleDouble(
        std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, presentDistanceMeters));
    const auto initialPower =
        doubleDouble::computeIntegerPowerThirteenDoubleDouble(doubleDouble::computeSquareRootDoubleDouble(
            doubleDouble::divideDoubleDouble(initialDistance, presentDistance)));
    const auto powerIncreasePerSecond = doubleDouble::divideDoubleDouble(
        doubleDouble::subtractDoubleDouble(detail::oneDoubleDouble, initialPower),
        doubleDouble::makeDoubleDouble(std::max(configuration.tidalCalibrationHorizonSeconds, 1.0)));
    const auto rawPower = doubleDouble::addDoubleDouble(
        initialPower, doubleDouble::multiplyDoubleDouble(clampedAge, powerIncreasePerSecond));
    const auto rates = detail::makeTidalSpinRates(configuration, presentDistance);
    const auto upperLock = detail::findUpperSynchronousLock(rates);
    const auto root = detail::computeClampedDistanceRoot(rawPower, upperLock);
    const auto distance =
        doubleDouble::multiplyDoubleDouble(presentDistance, doubleDouble::multiplyDoubleDouble(root, root));
    const auto spinRate = detail::computeEffectiveSpinRate(rates, root, rawPower, upperLock);
    return {distance, spinRate};
}

void evaluateTidalSpinAndPhase(const TidalSpinConfiguration& configuration,
                               const doubleDouble::DoubleDoubleValue& startAgeSeconds,
                               const doubleDouble::DoubleDoubleValue& signedDurationSeconds,
                               double& earthMoonDistanceMeters, double& spinAngularVelocityRadiansPerSecond,
                               doubleDouble::DoubleDoubleValue& integratedSpinAngleRadians,
                               LunarTidalTrajectory* lunarTrajectory) noexcept {
    const auto startAge = doubleDouble::maximumDoubleDouble(startAgeSeconds, detail::zeroDoubleDouble);
    const auto duration =
        doubleDouble::maximumDoubleDouble(signedDurationSeconds, doubleDouble::negateDoubleDouble(startAge));
    const double presentDistanceMeters = std::max(configuration.presentEarthMoonDistanceMeters, 1.0e6);
    const auto presentDistance = doubleDouble::makeDoubleDouble(presentDistanceMeters);
    if (!configuration.enableTidalSpinEvolution) {
        earthMoonDistanceMeters = configuration.presentEarthMoonDistanceMeters;
        spinAngularVelocityRadiansPerSecond = configuration.presentSiderealAngularVelocityRadiansPerSecond;
        integratedSpinAngleRadians = doubleDouble::multiplyDoubleDouble(
            doubleDouble::makeDoubleDouble(spinAngularVelocityRadiansPerSecond), duration);
        if (lunarTrajectory) {
            const auto lunarRate =
                detail::makeTidalSpinRates(configuration, presentDistance).presentLunarRadiansPerSecond;
            *lunarTrajectory = {doubleDouble::multiplyDoubleDouble(lunarRate, duration), duration,
                                doubleDouble::toDoubleValue(lunarRate)};
        }
        return;
    }

    const auto initialDistance = doubleDouble::makeDoubleDouble(
        std::clamp(configuration.initialEarthMoonDistanceMeters, 1.0e6, presentDistanceMeters));
    const auto initialPower =
        doubleDouble::computeIntegerPowerThirteenDoubleDouble(doubleDouble::computeSquareRootDoubleDouble(
            doubleDouble::divideDoubleDouble(initialDistance, presentDistance)));
    const auto powerIncreasePerSecond = doubleDouble::divideDoubleDouble(
        doubleDouble::subtractDoubleDouble(detail::oneDoubleDouble, initialPower),
        doubleDouble::makeDoubleDouble(std::max(configuration.tidalCalibrationHorizonSeconds, 1.0)));
    const auto startPower = doubleDouble::addDoubleDouble(
        initialPower, doubleDouble::multiplyDoubleDouble(startAge, powerIncreasePerSecond));
    const auto endAge = doubleDouble::addDoubleDouble(startAge, duration);
    const auto endPower =
        doubleDouble::addDoubleDouble(initialPower, doubleDouble::multiplyDoubleDouble(endAge, powerIncreasePerSecond));
    const auto rates = detail::makeTidalSpinRates(configuration, presentDistance);
    const auto upperLock = detail::findUpperSynchronousLock(rates);
    const auto endRoot = detail::computeClampedDistanceRoot(endPower, upperLock);
    const auto finalRate = detail::computeEffectiveSpinRate(rates, endRoot, endPower, upperLock);
    earthMoonDistanceMeters = doubleDouble::toDoubleValue(
        doubleDouble::multiplyDoubleDouble(presentDistance, doubleDouble::multiplyDoubleDouble(endRoot, endRoot)));
    spinAngularVelocityRadiansPerSecond = doubleDouble::toDoubleValue(finalRate);

    const bool backwards = doubleDouble::compareDoubleDouble(duration, detail::zeroDoubleDouble) < 0;
    const auto lowerPower = backwards ? endPower : startPower;
    const auto upperPower = backwards ? startPower : endPower;
    const auto forwardDuration = backwards ? doubleDouble::negateDoubleDouble(duration) : duration;
    const bool entirelyBelowFloor =
        doubleDouble::compareDoubleDouble(upperPower, detail::minimumNormalizedDistancePower) <= 0;
    const bool entirelyLocked =
        upperLock.exists && doubleDouble::compareDoubleDouble(lowerPower, upperLock.lockPower) >= 0;
    if (entirelyBelowFloor || entirelyLocked ||
        doubleDouble::compareDoubleDouble(powerIncreasePerSecond, detail::zeroDoubleDouble) == 0 ||
        doubleDouble::compareDoubleDouble(forwardDuration, detail::zeroDoubleDouble) == 0) {
        integratedSpinAngleRadians = doubleDouble::multiplyDoubleDouble(finalRate, duration);
        if (lunarTrajectory) {
            *lunarTrajectory = evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, endRoot, endRoot,
                                                            forwardDuration, detail::zeroDoubleDouble, backwards);
        }
        return;
    }

    const auto clampedLowerRoot = detail::computeClampedDistanceRoot(lowerPower, upperLock);
    const auto clampedUpperRoot = detail::computeClampedDistanceRoot(upperPower, upperLock);
    auto floorDuration = detail::zeroDoubleDouble;
    auto floorAngle = detail::zeroDoubleDouble;
    if (doubleDouble::compareDoubleDouble(lowerPower, detail::minimumNormalizedDistancePower) < 0) {
        floorDuration = doubleDouble::minimumDoubleDouble(
            forwardDuration, doubleDouble::divideDoubleDouble(
                                 doubleDouble::subtractDoubleDouble(detail::minimumNormalizedDistancePower, lowerPower),
                                 powerIncreasePerSecond));
        floorAngle = doubleDouble::multiplyDoubleDouble(
            detail::computeEffectiveSpinRate(rates, clampedLowerRoot, lowerPower, upperLock), floorDuration);
    }

    auto lockedDuration = detail::zeroDoubleDouble;
    auto lockedAngle = detail::zeroDoubleDouble;
    if (upperLock.exists && doubleDouble::compareDoubleDouble(upperPower, upperLock.lockPower) > 0) {
        const auto remainingAfterFloor = doubleDouble::subtractDoubleDouble(forwardDuration, floorDuration);
        lockedDuration = doubleDouble::minimumDoubleDouble(
            remainingAfterFloor,
            doubleDouble::divideDoubleDouble(doubleDouble::subtractDoubleDouble(upperPower, upperLock.lockPower),
                                             powerIncreasePerSecond));
        lockedAngle = doubleDouble::multiplyDoubleDouble(detail::computeSynchronousSpinRate(rates, upperLock.lockRoot),
                                                         lockedDuration);
    }

    const auto varyingDuration = doubleDouble::maximumDoubleDouble(
        detail::zeroDoubleDouble,
        doubleDouble::subtractDoubleDouble(doubleDouble::subtractDoubleDouble(forwardDuration, floorDuration),
                                           lockedDuration));
    if (lunarTrajectory) {
        *lunarTrajectory =
            evaluateLunarTidalTrajectory(rates.presentLunarRadiansPerSecond, clampedLowerRoot, clampedUpperRoot,
                                         floorDuration, varyingDuration, backwards, lockedDuration);
    }
    const auto varyingAngle = doubleDouble::compareDoubleDouble(varyingDuration, detail::zeroDoubleDouble) > 0
                                  ? detail::integrateVaryingSpin(rates, clampedLowerRoot, clampedUpperRoot,
                                                                 powerIncreasePerSecond, varyingDuration)
                                  : detail::zeroDoubleDouble;
    const auto forwardAngle =
        doubleDouble::addDoubleDouble(doubleDouble::addDoubleDouble(floorAngle, varyingAngle), lockedAngle);
    integratedSpinAngleRadians = backwards ? doubleDouble::negateDoubleDouble(forwardAngle) : forwardAngle;
}

} // namespace derivean::simulation::astronomy
