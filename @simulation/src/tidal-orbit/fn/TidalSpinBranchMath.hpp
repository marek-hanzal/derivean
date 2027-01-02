#pragma once

#include "double-double/fn/DoubleDoubleOperations.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "tidal-orbit/fn/ComputeTidalDistanceRootPowerFactor.hpp"
#include "tidal-orbit/schema/TidalSpinConfiguration.hpp"
#include "tidal-orbit/schema/TidalSpinRates.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::astronomy::detail {

inline constexpr doubleDouble::DoubleDoubleValue zeroDoubleDouble = doubleDouble::makeDoubleDouble(0.0);
inline constexpr doubleDouble::DoubleDoubleValue oneDoubleDouble = doubleDouble::makeDoubleDouble(1.0);
inline constexpr doubleDouble::DoubleDoubleValue minimumNormalizedDistancePower =
    doubleDouble::makeDoubleDouble(1.0e-12);
inline constexpr doubleDouble::DoubleDoubleValue gravitationalConstantDoubleDouble =
    doubleDouble::makeDoubleDouble(gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared);

struct UpperSynchronousLock {
    bool exists = false;
    doubleDouble::DoubleDoubleValue lockRoot = oneDoubleDouble;
    doubleDouble::DoubleDoubleValue lockPower = oneDoubleDouble;
};

[[nodiscard]] inline doubleDouble::DoubleDoubleValue computeFreeSpinRate(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& distanceRoot) noexcept {
    return doubleDouble::addDoubleDouble(
        rates.presentSiderealRadiansPerSecond,
        doubleDouble::multiplyDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond,
                                           doubleDouble::subtractDoubleDouble(oneDoubleDouble, distanceRoot)));
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue computeSynchronousSpinRate(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& distanceRoot) noexcept {
    return doubleDouble::divideDoubleDouble(
        rates.presentLunarRadiansPerSecond,
        doubleDouble::multiplyDoubleDouble(doubleDouble::multiplyDoubleDouble(distanceRoot, distanceRoot),
                                           distanceRoot));
}

[[nodiscard]] inline bool isSynchronousSpinRegime(const TidalSpinRates& rates,
                                                  const doubleDouble::DoubleDoubleValue& distanceRoot) noexcept {
    return doubleDouble::compareDoubleDouble(computeFreeSpinRate(rates, distanceRoot),
                                             computeSynchronousSpinRate(rates, distanceRoot)) < 0;
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue integrateSpinBranch(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& startRoot,
    const doubleDouble::DoubleDoubleValue& endRoot, const doubleDouble::DoubleDoubleValue& durationSeconds,
    bool synchronous) noexcept {
    if (synchronous) {
        const auto meanRate = doubleDouble::multiplyDoubleDouble(
            computeSynchronousSpinRate(rates, endRoot), computeTidalDistanceRootPowerFactor(startRoot, endRoot, -3));
        return doubleDouble::multiplyDoubleDouble(meanRate, durationSeconds);
    }
    const auto meanRoot =
        doubleDouble::multiplyDoubleDouble(endRoot, computeTidalDistanceRootPowerFactor(startRoot, endRoot, 1));
    return doubleDouble::multiplyDoubleDouble(computeFreeSpinRate(rates, meanRoot), durationSeconds);
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue findSynchronousTransition(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& startRoot,
    const doubleDouble::DoubleDoubleValue& endRoot, bool startsSynchronous) noexcept {
    double lowerRoot = doubleDouble::toDoubleValue(startRoot);
    double upperRoot = doubleDouble::toDoubleValue(endRoot);
    double middleRoot = std::midpoint(lowerRoot, upperRoot);
    while (lowerRoot < middleRoot && middleRoot < upperRoot) {
        if (isSynchronousSpinRegime(rates, doubleDouble::makeDoubleDouble(middleRoot)) == startsSynchronous) {
            lowerRoot = middleRoot;
        } else {
            upperRoot = middleRoot;
        }
        middleRoot = std::midpoint(lowerRoot, upperRoot);
    }
    return doubleDouble::clampDoubleDouble(doubleDouble::makeDoubleDouble(middleRoot), startRoot, endRoot);
}

// Solves the unique upper double-synchronous tidal lock root r_lock > r_peak where Omega_free(r) == n_moon(r).
// Once reached, orbital recession halts (da/dt = 0) so total planar angular momentum stays strictly conserved.
[[nodiscard]] inline UpperSynchronousLock findUpperSynchronousLock(const TidalSpinRates& rates) noexcept {
    if (!std::isfinite(rates.presentSiderealRadiansPerSecond.highPart) ||
        !std::isfinite(rates.orbitalAngularMomentumScaleRadiansPerSecond.highPart) ||
        !std::isfinite(rates.presentLunarRadiansPerSecond.highPart) ||
        doubleDouble::compareDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond, zeroDoubleDouble) <= 0 ||
        doubleDouble::compareDoubleDouble(rates.presentLunarRadiansPerSecond, zeroDoubleDouble) <= 0) {
        return {};
    }
    const auto peakRoot = doubleDouble::computeSquareRootDoubleDouble(
        doubleDouble::computeSquareRootDoubleDouble(doubleDouble::divideDoubleDouble(
            doubleDouble::multiplyDoubleDouble(doubleDouble::makeDoubleDouble(3.0), rates.presentLunarRadiansPerSecond),
            rates.orbitalAngularMomentumScaleRadiansPerSecond)));
    if (!std::isfinite(peakRoot.highPart) || isSynchronousSpinRegime(rates, peakRoot)) {
        return {};
    }
    const double zeroFreeRoot =
        1.0 + std::max(0.0, doubleDouble::toDoubleValue(rates.presentSiderealRadiansPerSecond)) /
                  doubleDouble::toDoubleValue(rates.orbitalAngularMomentumScaleRadiansPerSecond);
    auto upperBracket =
        doubleDouble::makeDoubleDouble(std::max(doubleDouble::toDoubleValue(peakRoot) * 1.5, zeroFreeRoot + 1.0));
    constexpr int maximumUpperBracketDoublings = 128;
    int doublingIteration = 0;
    while (std::isfinite(upperBracket.highPart) && !isSynchronousSpinRegime(rates, upperBracket) &&
           doublingIteration < maximumUpperBracketDoublings) {
        upperBracket = doubleDouble::multiplyDoubleDouble(upperBracket, doubleDouble::makeDoubleDouble(2.0));
        ++doublingIteration;
    }
    if (!std::isfinite(upperBracket.highPart) || !isSynchronousSpinRegime(rates, upperBracket)) {
        return {};
    }
    auto root = findSynchronousTransition(rates, peakRoot, upperBracket, false);
    // Polish to full 106-bit double-word accuracy so split intervals across the lock transition match to < 1e-15.
    for (int iteration = 0; iteration < 3; ++iteration) {
        const auto synchronousRate = computeSynchronousSpinRate(rates, root);
        const auto residual = doubleDouble::subtractDoubleDouble(computeFreeSpinRate(rates, root), synchronousRate);
        const auto derivative = doubleDouble::subtractDoubleDouble(
            doubleDouble::divideDoubleDouble(
                doubleDouble::multiplyDoubleDouble(doubleDouble::makeDoubleDouble(3.0), synchronousRate), root),
            rates.orbitalAngularMomentumScaleRadiansPerSecond);
        if (doubleDouble::compareDoubleDouble(derivative, zeroDoubleDouble) == 0) {
            break;
        }
        root = doubleDouble::clampDoubleDouble(
            doubleDouble::subtractDoubleDouble(root, doubleDouble::divideDoubleDouble(residual, derivative)), peakRoot,
            upperBracket);
    }
    const auto lockPower = doubleDouble::computeIntegerPowerThirteenDoubleDouble(root);
    if (!std::isfinite(root.highPart) || !std::isfinite(lockPower.highPart)) {
        return {};
    }
    return {true, root, lockPower};
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue durationBeforeRoot(
    const doubleDouble::DoubleDoubleValue& startRoot, const doubleDouble::DoubleDoubleValue& splitRoot,
    const doubleDouble::DoubleDoubleValue& powerIncreasePerSecond,
    const doubleDouble::DoubleDoubleValue& durationSeconds) noexcept {
    const auto powerIncrease =
        doubleDouble::subtractDoubleDouble(doubleDouble::computeIntegerPowerThirteenDoubleDouble(splitRoot),
                                           doubleDouble::computeIntegerPowerThirteenDoubleDouble(startRoot));
    return doubleDouble::clampDoubleDouble(doubleDouble::divideDoubleDouble(powerIncrease, powerIncreasePerSecond),
                                           zeroDoubleDouble, durationSeconds);
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue integrateOneTransition(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& startRoot,
    const doubleDouble::DoubleDoubleValue& endRoot, const doubleDouble::DoubleDoubleValue& powerIncreasePerSecond,
    const doubleDouble::DoubleDoubleValue& durationSeconds, bool startsSynchronous) noexcept {
    const auto transitionRoot = findSynchronousTransition(rates, startRoot, endRoot, startsSynchronous);
    const auto firstDuration = durationBeforeRoot(startRoot, transitionRoot, powerIncreasePerSecond, durationSeconds);
    return doubleDouble::addDoubleDouble(
        integrateSpinBranch(rates, startRoot, transitionRoot, firstDuration, startsSynchronous),
        integrateSpinBranch(rates, transitionRoot, endRoot,
                            doubleDouble::subtractDoubleDouble(durationSeconds, firstDuration), !startsSynchronous));
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue integrateVaryingSpin(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& startRoot,
    const doubleDouble::DoubleDoubleValue& endRoot, const doubleDouble::DoubleDoubleValue& powerIncreasePerSecond,
    const doubleDouble::DoubleDoubleValue& durationSeconds) noexcept {
    const bool startsSynchronous = isSynchronousSpinRegime(rates, startRoot);
    const bool endsSynchronous = isSynchronousSpinRegime(rates, endRoot);
    if (startsSynchronous != endsSynchronous) {
        return integrateOneTransition(rates, startRoot, endRoot, powerIncreasePerSecond, durationSeconds,
                                      startsSynchronous);
    }
    if (startsSynchronous &&
        doubleDouble::compareDoubleDouble(rates.orbitalAngularMomentumScaleRadiansPerSecond, zeroDoubleDouble) > 0) {
        const auto peakRoot = doubleDouble::computeSquareRootDoubleDouble(doubleDouble::computeSquareRootDoubleDouble(
            doubleDouble::divideDoubleDouble(doubleDouble::multiplyDoubleDouble(doubleDouble::makeDoubleDouble(3.0),
                                                                                rates.presentLunarRadiansPerSecond),
                                             rates.orbitalAngularMomentumScaleRadiansPerSecond)));
        if (doubleDouble::compareDoubleDouble(startRoot, peakRoot) < 0 &&
            doubleDouble::compareDoubleDouble(peakRoot, endRoot) < 0 && !isSynchronousSpinRegime(rates, peakRoot)) {
            const auto firstDuration = durationBeforeRoot(startRoot, peakRoot, powerIncreasePerSecond, durationSeconds);
            return doubleDouble::addDoubleDouble(
                integrateOneTransition(rates, startRoot, peakRoot, powerIncreasePerSecond, firstDuration, true),
                integrateOneTransition(rates, peakRoot, endRoot, powerIncreasePerSecond,
                                       doubleDouble::subtractDoubleDouble(durationSeconds, firstDuration), false));
        }
    }
    return integrateSpinBranch(rates, startRoot, endRoot, durationSeconds, startsSynchronous);
}

[[nodiscard]] inline TidalSpinRates makeTidalSpinRates(
    const TidalSpinConfiguration& configuration, const doubleDouble::DoubleDoubleValue& presentDistance) noexcept {
    const auto totalMass = doubleDouble::maximumDoubleDouble(
        doubleDouble::makeDoubleDoubleFromSum(configuration.earthMassKilograms, configuration.moonMassKilograms),
        oneDoubleDouble);
    const auto reducedMass = doubleDouble::divideDoubleDouble(
        doubleDouble::makeDoubleDoubleFromProduct(configuration.earthMassKilograms, configuration.moonMassKilograms),
        totalMass);
    const auto gravitationalParameter =
        doubleDouble::multiplyDoubleDouble(gravitationalConstantDoubleDouble, totalMass);
    const auto distanceCubed = doubleDouble::multiplyDoubleDouble(
        doubleDouble::multiplyDoubleDouble(presentDistance, presentDistance), presentDistance);
    return TidalSpinRates{
        doubleDouble::makeDoubleDouble(configuration.presentSiderealAngularVelocityRadiansPerSecond),
        doubleDouble::divideDoubleDouble(
            doubleDouble::multiplyDoubleDouble(
                reducedMass, doubleDouble::computeSquareRootDoubleDouble(
                                 doubleDouble::multiplyDoubleDouble(gravitationalParameter, presentDistance))),
            doubleDouble::makeDoubleDouble(std::max(configuration.earthMomentOfInertiaKilogramMetersSquared, 1.0))),
        doubleDouble::computeSquareRootDoubleDouble(
            doubleDouble::divideDoubleDouble(gravitationalParameter, distanceCubed)),
    };
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue computeClampedDistanceRoot(
    const doubleDouble::DoubleDoubleValue& rawPower, const UpperSynchronousLock& upperLock) noexcept {
    if (upperLock.exists && doubleDouble::compareDoubleDouble(rawPower, upperLock.lockPower) >= 0) {
        return upperLock.lockRoot;
    }
    return doubleDouble::computeThirteenthRootDoubleDouble(
        doubleDouble::maximumDoubleDouble(rawPower, minimumNormalizedDistancePower));
}

[[nodiscard]] inline doubleDouble::DoubleDoubleValue computeEffectiveSpinRate(
    const TidalSpinRates& rates, const doubleDouble::DoubleDoubleValue& clampedRoot,
    const doubleDouble::DoubleDoubleValue& rawPower, const UpperSynchronousLock& upperLock) noexcept {
    if (upperLock.exists && doubleDouble::compareDoubleDouble(rawPower, upperLock.lockPower) >= 0) {
        return computeSynchronousSpinRate(rates, upperLock.lockRoot);
    }
    return doubleDouble::maximumDoubleDouble(computeFreeSpinRate(rates, clampedRoot),
                                             computeSynchronousSpinRate(rates, clampedRoot));
}

} // namespace derivean::simulation::astronomy::detail
