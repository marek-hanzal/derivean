#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicPlanetaryAxisFrame {
    core::Vector3Double crossRidgeAxis{};
    core::Vector3Double alongAxisOne{};
    core::Vector3Double alongAxisTwo{};
    double phaseOffsetZero = 0.0;
    double phaseOffsetOne = 0.0;
};

[[nodiscard]] inline double evaluatePolynomialSmoothMaximum(double firstValue, double secondValue,
                                                            double smoothingWidth) noexcept {
    if (!(smoothingWidth > 1.0e-9)) {
        return std::max(firstValue, secondValue);
    }
    const double blendFraction = std::clamp(0.5 + 0.5 * (secondValue - firstValue) / smoothingWidth, 0.0, 1.0);
    return std::lerp(firstValue, secondValue, blendFraction) + smoothingWidth * blendFraction * (1.0 - blendFraction);
}

[[nodiscard]] inline double evaluatePolynomialSmoothMinimum(double firstValue, double secondValue,
                                                            double smoothingWidth) noexcept {
    if (!(smoothingWidth > 1.0e-9)) {
        return std::min(firstValue, secondValue);
    }
    const double blendFraction = std::clamp(0.5 + 0.5 * (secondValue - firstValue) / smoothingWidth, 0.0, 1.0);
    return std::lerp(secondValue, firstValue, blendFraction) - smoothingWidth * blendFraction * (1.0 - blendFraction);
}

[[nodiscard]] inline double wrapUnitIntervalPhase(double unboundedCycles) noexcept {
    return unboundedCycles - std::floor(unboundedCycles);
}

// Globally constant planet-fixed orthonormal triad rotated deterministically from planetSeed (zero spatial derivative).
// Returned by value so callers holding a basis cannot alias the direct-mapped thread_local cache slot on nested misses.
[[nodiscard]] inline std::array<core::Vector3Double, 3U> buildGlobalSeededRotationBasis(
    std::uint64_t planetSeed) noexcept {
    struct CachedRotationBasisEntry {
        std::uint64_t seed = 0U;
        bool initialized = false;
        std::array<core::Vector3Double, 3U> basis{};
    };

    thread_local std::array<CachedRotationBasisEntry, 16U> cache{};
    CachedRotationBasisEntry& slot = cache[mixSplitMix64Bits(planetSeed) & 15U];
    if (slot.initialized && slot.seed == planetSeed) {
        return slot.basis;
    }
    const std::uint64_t hashOne = mixSplitMix64Bits(planetSeed ^ 0x4F524F47454E4931ULL);
    const std::uint64_t hashTwo = mixSplitMix64Bits(hashOne ^ 0x4F524F47454E4932ULL);
    const std::uint64_t hashThree = mixSplitMix64Bits(hashTwo ^ 0x4F524F47454E4933ULL);
    const double yawRadians = 2.0 * std::numbers::pi * convertBitsToUnitDouble(hashOne);
    const double pitchCosine = 2.0 * convertBitsToUnitDouble(hashTwo) - 1.0;
    const double pitchSine = std::sqrt(std::max(0.0, 1.0 - pitchCosine * pitchCosine));
    const double rollRadians = 2.0 * std::numbers::pi * convertBitsToUnitDouble(hashThree);
    const core::Vector3Double axisZero{pitchSine * std::cos(yawRadians), pitchCosine, pitchSine * std::sin(yawRadians)};
    const core::Vector3Double referenceAxis =
        std::abs(axisZero.coordinateY) < 0.85 ? core::Vector3Double{0.0, 1.0, 0.0} : core::Vector3Double{1.0, 0.0, 0.0};
    const core::Vector3Double tangentZero =
        sanitizeUnitDirectionVector(core::computeCrossProduct(referenceAxis, axisZero));
    const core::Vector3Double tangentOne =
        sanitizeUnitDirectionVector(core::computeCrossProduct(axisZero, tangentZero));
    const core::Vector3Double axisOne = core::addVectors(core::scaleVector(tangentZero, std::cos(rollRadians)),
                                                         core::scaleVector(tangentOne, std::sin(rollRadians)));
    const core::Vector3Double axisTwo = sanitizeUnitDirectionVector(core::computeCrossProduct(axisZero, axisOne));
    slot.seed = planetSeed;
    slot.initialized = true;
    slot.basis = {axisZero, sanitizeUnitDirectionVector(axisOne), axisTwo};
    return slot.basis;
}

// Six antipodal icosahedral axes rotated globally by planetSeed: max angle to any tangent vector <= 37.38 deg.
// Returned by value so callers holding frames cannot alias the direct-mapped thread_local cache slot on nested misses.
[[nodiscard]] inline std::array<OrogenicPlanetaryAxisFrame, 6U> buildGlobalIcosahedralAxisFrames(
    std::uint64_t planetSeed) noexcept {
    struct CachedAxisFrameEntry {
        std::uint64_t seed = 0U;
        bool initialized = false;
        std::array<OrogenicPlanetaryAxisFrame, 6U> frames{};
    };

    thread_local std::array<CachedAxisFrameEntry, 16U> cache{};
    CachedAxisFrameEntry& slot = cache[mixSplitMix64Bits(planetSeed) & 15U];
    if (slot.initialized && slot.seed == planetSeed) {
        return slot.frames;
    }
    constexpr double goldenRatio = 1.6180339887498948482;
    const double inverseNorm = 1.0 / std::sqrt(1.0 + goldenRatio * goldenRatio);
    const std::array<core::Vector3Double, 6U> canonicalAxes{{
        {0.0, inverseNorm, goldenRatio * inverseNorm},
        {0.0, inverseNorm, -goldenRatio * inverseNorm},
        {inverseNorm, goldenRatio * inverseNorm, 0.0},
        {inverseNorm, -goldenRatio * inverseNorm, 0.0},
        {goldenRatio * inverseNorm, 0.0, inverseNorm},
        {-goldenRatio * inverseNorm, 0.0, inverseNorm},
    }};
    const auto& rotationBasis = buildGlobalSeededRotationBasis(planetSeed);
    std::array<OrogenicPlanetaryAxisFrame, 6U> frames{};
    for (std::size_t frameIndex = 0U; frameIndex < 6U; ++frameIndex) {
        const core::Vector3Double& local = canonicalAxes[frameIndex];
        const core::Vector3Double rotatedAxis = sanitizeUnitDirectionVector(
            core::addVectors(core::addVectors(core::scaleVector(rotationBasis[0U], local.coordinateX),
                                              core::scaleVector(rotationBasis[1U], local.coordinateY)),
                             core::scaleVector(rotationBasis[2U], local.coordinateZ)));
        const core::Vector3Double helper = std::abs(rotatedAxis.coordinateY) < 0.85
                                               ? core::Vector3Double{0.0, 1.0, 0.0}
                                               : core::Vector3Double{1.0, 0.0, 0.0};
        const core::Vector3Double alongOne =
            sanitizeUnitDirectionVector(core::computeCrossProduct(helper, rotatedAxis));
        const core::Vector3Double alongTwo =
            sanitizeUnitDirectionVector(core::computeCrossProduct(rotatedAxis, alongOne));
        const std::uint64_t phaseSeed =
            mixSplitMix64Bits(planetSeed ^ (static_cast<std::uint64_t>(frameIndex + 1U) * 0x9E3779B97F4A7C15ULL));
        frames[frameIndex] = OrogenicPlanetaryAxisFrame{
            .crossRidgeAxis = rotatedAxis,
            .alongAxisOne = alongOne,
            .alongAxisTwo = alongTwo,
            .phaseOffsetZero = 2.0 * std::numbers::pi * convertBitsToUnitDouble(phaseSeed),
            .phaseOffsetOne = 2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(phaseSeed)),
        };
    }
    slot.seed = planetSeed;
    slot.initialized = true;
    slot.frames = frames;
    return slot.frames;
}

[[nodiscard]] inline std::array<double, 6U> computeOrogenicAxisWeights(
    const core::Vector3Double& unitDirection, const core::Vector3Double& tectonicStrikeWorldUnit,
    const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames) noexcept {
    const core::Vector3Double crossStrike =
        sanitizeUnitDirectionVector(core::computeCrossProduct(unitDirection, tectonicStrikeWorldUnit));
    std::array<double, 6U> weights{};
    double weightSum = 0.0;
    for (std::size_t frameIndex = 0U; frameIndex < 6U; ++frameIndex) {
        const double alignment = std::abs(core::computeDotProduct(frames[frameIndex].crossRidgeAxis, crossStrike));
        const double clipped = std::max(0.0, alignment - 0.55);
        const double cubicWeight = clipped * clipped * clipped;
        weights[frameIndex] = cubicWeight;
        weightSum += cubicWeight;
    }
    if (weightSum > 1.0e-12) {
        const double inverseSum = 1.0 / weightSum;
        for (double& weight : weights) {
            weight *= inverseSum;
        }
    } else {
        weights[0U] = 1.0;
    }
    return weights;
}

// Rotates a planet-fixed 3D coordinate into one of the globally constant icosahedral frames to break grid alignment.
[[nodiscard]] inline core::Vector3Double rotatePositionIntoAxisFrame(const core::Vector3Double& positionMeters,
                                                                     const OrogenicPlanetaryAxisFrame& frame) noexcept {
    return core::Vector3Double{
        core::computeDotProduct(positionMeters, frame.crossRidgeAxis),
        core::computeDotProduct(positionMeters, frame.alongAxisOne),
        core::computeDotProduct(positionMeters, frame.alongAxisTwo),
    };
}

// Sharp C1-continuous knife-edge ridged multifractal octave (Musgrave, Kolb & Mace 1989; docs/credits.md) in [0, 1].
[[nodiscard]] inline double evaluateSharpRidgedOctave(const core::Vector3Double& positionMeters,
                                                      const OrogenicPlanetaryAxisFrame& frame, double scaleMeters,
                                                      double sharpeningExponent, std::uint64_t seed) noexcept {
    constexpr double crestRounding = 0.022;
    const core::Vector3Double rotatedPosition = rotatePositionIntoAxisFrame(positionMeters, frame);
    const double signedValue = evaluateSmoothLatticeNoiseSigned(rotatedPosition, scaleMeters, seed);
    const double smoothedAbs = (std::sqrt(signedValue * signedValue + crestRounding * crestRounding) - crestRounding) /
                               (std::sqrt(1.0 + crestRounding * crestRounding) - crestRounding);
    return std::pow(std::clamp(1.0 - smoothedAbs, 0.0, 1.0), sharpeningExponent);
}

// Asymmetric knife-edge alpine arete: sharp convex summit crest sweeping into concave glacial flanks.
[[nodiscard]] inline double evaluateAsymmetricAreteProfile(double wrappedPhase, double steepScarpFraction,
                                                           double concavityExponent) noexcept {
    constexpr double crestRoundingRadius = 0.016;
    const double rawDistance = (wrappedPhase < steepScarpFraction)
                                   ? ((steepScarpFraction - wrappedPhase) / steepScarpFraction)
                                   : ((wrappedPhase - steepScarpFraction) / (1.0 - steepScarpFraction));
    const double normalizedRounding = std::sqrt(1.0 + crestRoundingRadius * crestRoundingRadius) - crestRoundingRadius;
    const double smoothedDistance =
        (std::sqrt(rawDistance * rawDistance + crestRoundingRadius * crestRoundingRadius) - crestRoundingRadius) /
        normalizedRounding;
    return std::pow(std::clamp(1.0 - smoothedDistance, 0.0, 1.0), concavityExponent);
}

// Smooth-min 3D Voronoi bowl factor in normalized cell units; bisectors sculpt crisp pyramidal horns & aretes.
[[nodiscard]] inline double evaluateGlacialCirqueBowlFactor(const core::Vector3Double& sphereSurfaceMeters,
                                                            double cellScaleMeters, std::uint64_t planetSeed) noexcept {
    const double scaledX = sphereSurfaceMeters.coordinateX / cellScaleMeters;
    const double scaledY = sphereSurfaceMeters.coordinateY / cellScaleMeters;
    const double scaledZ = sphereSurfaceMeters.coordinateZ / cellScaleMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double localX = scaledX - floorX;
    const double localY = scaledY - floorY;
    const double localZ = scaledZ - floorZ;

    double nearestSquared = std::numeric_limits<double>::infinity();
    double secondSquared = std::numeric_limits<double>::infinity();
    const std::uint64_t cirqueSeed = planetSeed ^ 0x43495251554531ULL;
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, cirqueSeed);
                const std::uint64_t hashY = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashZ = mixSplitMix64Bits(hashY ^ 0x2545F4914F6CDD1DULL);
                const double deltaX =
                    static_cast<double>(offsetX) + 0.18 + 0.64 * convertBitsToUnitDouble(cellHash) - localX;
                const double deltaY =
                    static_cast<double>(offsetY) + 0.18 + 0.64 * convertBitsToUnitDouble(hashY) - localY;
                const double deltaZ =
                    static_cast<double>(offsetZ) + 0.18 + 0.64 * convertBitsToUnitDouble(hashZ) - localZ;
                const double squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                if (squaredDistance < nearestSquared) {
                    secondSquared = nearestSquared;
                    nearestSquared = squaredDistance;
                } else if (squaredDistance < secondSquared) {
                    secondSquared = squaredDistance;
                }
            }
        }
    }
    const double smoothNearestDistance =
        evaluatePolynomialSmoothMinimum(std::sqrt(nearestSquared), std::sqrt(secondSquared), 0.045);
    const double normalizedRadius = std::clamp(smoothNearestDistance / 0.58, 0.0, 1.0);
    return std::pow(1.0 - normalizedRadius * normalizedRadius, 1.65);
}

} // namespace derivean::engine::terrainArchetypes::detail
