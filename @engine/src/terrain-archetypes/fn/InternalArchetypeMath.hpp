#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline core::Vector3Double sanitizeUnitDirectionVector(const core::Vector3Double& rawDirection) noexcept {
    if (!core::finitePosition(rawDirection)) {
        return core::Vector3Double{0.0, 1.0, 0.0};
    }
    const double length = core::computeVectorLength(rawDirection);
    if (!(length > 1.0e-12)) {
        return core::Vector3Double{0.0, 1.0, 0.0};
    }
    return core::scaleVector(rawDirection, 1.0 / length);
}

[[nodiscard]] inline double sanitizeFiniteDouble(double value, double fallbackValue = 0.0) noexcept {
    return std::isfinite(value) ? value : fallbackValue;
}

[[nodiscard]] inline double sanitizeNonNegativeDouble(double value) noexcept {
    return (std::isfinite(value) && value > 0.0) ? value : 0.0;
}

[[nodiscard]] inline double sanitizeClampedUnitDouble(double value) noexcept {
    return std::isfinite(value) ? std::clamp(value, 0.0, 1.0) : 0.0;
}

[[nodiscard]] inline glm::vec3 sanitizeLinearAlbedoRgb(const glm::vec3& albedoRgb) noexcept {
    const auto sanitizeChannel = [](float channelValue) noexcept -> float {
        return std::isfinite(channelValue) ? std::clamp(channelValue, 0.0f, 1.0f) : 0.0f;
    };
    return glm::vec3{sanitizeChannel(albedoRgb.r), sanitizeChannel(albedoRgb.g), sanitizeChannel(albedoRgb.b)};
}

[[nodiscard]] inline double evaluateHermiteSmoothStep(double edgeStart, double edgeEnd, double value) noexcept {
    if (!std::isfinite(value)) {
        return 0.0;
    }
    const double span = edgeEnd - edgeStart;
    if (!(span > 0.0)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] inline double evaluateWavelengthNyquistWeight(double featureWavelengthMeters,
                                                            double horizontalFilterWidthMeters) noexcept {
    if (!(featureWavelengthMeters > 1.0e-6)) {
        return 0.0;
    }
    const double safeFilter = sanitizeNonNegativeDouble(horizontalFilterWidthMeters);
    return 1.0 - evaluateHermiteSmoothStep(0.18 * featureWavelengthMeters, 0.45 * featureWavelengthMeters, safeFilter);
}

[[nodiscard]] inline double evaluateThreeDimensionalFilterGate(double horizontalFilterWidthMeters) noexcept {
    return 1.0 - evaluateHermiteSmoothStep(archetypeThreeDimensionalFadeStartFilterMeters,
                                           archetypeThreeDimensionalCutoffFilterMeters,
                                           sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
}

[[nodiscard]] inline double evaluateThreeDimensionalLodGate(const ArchetypeLodContext& lodContext) noexcept {
    if (lodContext.lodLevel > archetypeThreeDimensionalMaximumLodLevel) {
        return 0.0;
    }
    return evaluateThreeDimensionalFilterGate(lodContext.horizontalFilterWidthMeters);
}

[[nodiscard]] inline double evaluateMicroClutterVisibilityWeight(const ArchetypeLodContext& lodContext) noexcept {
    if (lodContext.lodLevel > microClutterMaximumLodLevel) {
        return 0.0;
    }
    const double safeDistance = sanitizeNonNegativeDouble(lodContext.distanceToObserverMeters);
    const double safeMetersPerPixel = sanitizeNonNegativeDouble(lodContext.metersPerPixel);
    if (safeDistance >= microClutterCutoffDistanceMeters || safeMetersPerPixel >= microClutterCutoffMetersPerPixel) {
        return 0.0;
    }
    const double distanceWeight = 1.0 - evaluateHermiteSmoothStep(microClutterFadeStartDistanceMeters,
                                                                  microClutterCutoffDistanceMeters, safeDistance);
    const double pixelWeight = 1.0 - evaluateHermiteSmoothStep(microClutterFadeStartMetersPerPixel,
                                                               microClutterCutoffMetersPerPixel, safeMetersPerPixel);
    return std::clamp(distanceWeight * pixelWeight, 0.0, 1.0);
}

// Deterministic SplitMix64 mixing step (Steele, Lea & Flood 2014, OOPSLA '14, section 4; docs/credits.md).
[[nodiscard]] inline std::uint64_t mixSplitMix64Bits(std::uint64_t seedState) noexcept {
    std::uint64_t mixedBits = seedState + 0x9E3779B97F4A7C15ULL;
    mixedBits = (mixedBits ^ (mixedBits >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixedBits = (mixedBits ^ (mixedBits >> 27U)) * 0x94D049BB133111EBULL;
    return mixedBits ^ (mixedBits >> 31U);
}

[[nodiscard]] inline double convertBitsToUnitDouble(std::uint64_t randomBits) noexcept {
    constexpr double inverseMantissaScale = 1.0 / 9007199254740992.0; // 2^-53
    return static_cast<double>(randomBits >> 11U) * inverseMantissaScale;
}

[[nodiscard]] inline std::uint64_t combineSignatureHashWord(std::uint64_t accumulatorHash,
                                                            std::uint64_t wordValue) noexcept {
    return mixSplitMix64Bits(accumulatorHash ^ mixSplitMix64Bits(wordValue));
}

[[nodiscard]] inline std::uint64_t combineSignatureHashDouble(std::uint64_t accumulatorHash,
                                                              double numericValue) noexcept {
    const double canonicalValue = (std::isfinite(numericValue) && numericValue != 0.0) ? numericValue : 0.0;
    return combineSignatureHashWord(accumulatorHash, std::bit_cast<std::uint64_t>(canonicalValue));
}

[[nodiscard]] inline std::uint64_t combineSignatureHashFloat(std::uint64_t accumulatorHash,
                                                             float numericValue) noexcept {
    const float canonicalValue = (std::isfinite(numericValue) && numericValue != 0.0f) ? numericValue : 0.0f;
    return combineSignatureHashWord(accumulatorHash,
                                    static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(canonicalValue)));
}

[[nodiscard]] inline std::uint64_t hashLatticeCoordinates(std::int64_t latticeX, std::int64_t latticeY,
                                                          std::int64_t latticeZ, std::uint64_t planetSeed) noexcept {
    const std::uint64_t mixedX = static_cast<std::uint64_t>(latticeX) * 0x9E3779B97F4A7C15ULL;
    const std::uint64_t mixedY = static_cast<std::uint64_t>(latticeY) * 0xBF58476D1CE4E5B9ULL;
    const std::uint64_t mixedZ = static_cast<std::uint64_t>(latticeZ) * 0x94D049BB133111EBULL;
    return mixSplitMix64Bits(planetSeed ^ mixedX ^ (mixedY << 1U) ^ (mixedZ << 2U));
}

// Deterministic 3D Worley cell-boundary distance (secondNearest - nearest) in [0, 1] for fractured crust plates.
[[nodiscard]] inline double evaluateCellularFractureEdgeDistance(const core::Vector3Double& positionMeters,
                                                                 double cellScaleMeters,
                                                                 std::uint64_t planetSeed) noexcept {
    if (!(cellScaleMeters > 0.0) || !std::isfinite(positionMeters.coordinateX) ||
        !std::isfinite(positionMeters.coordinateY) || !std::isfinite(positionMeters.coordinateZ)) {
        return 0.5;
    }
    const double scaledX = positionMeters.coordinateX / cellScaleMeters;
    const double scaledY = positionMeters.coordinateY / cellScaleMeters;
    const double scaledZ = positionMeters.coordinateZ / cellScaleMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseCellX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseCellY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseCellZ = static_cast<std::int64_t>(floorZ);
    const double fractionX = scaledX - floorX;
    const double fractionY = scaledY - floorY;
    const double fractionZ = scaledZ - floorZ;

    double nearestSquaredDistance = std::numeric_limits<double>::infinity();
    double secondNearestSquaredDistance = std::numeric_limits<double>::infinity();
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashLatticeCoordinates(baseCellX + offsetX, baseCellY + offsetY, baseCellZ + offsetZ, planetSeed);
                const std::uint64_t hashY = mixSplitMix64Bits(cellHash ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashZ = mixSplitMix64Bits(hashY ^ 0x2545F4914F6CDD1DULL);
                const double jitterX = 0.15 + 0.70 * convertBitsToUnitDouble(cellHash);
                const double jitterY = 0.15 + 0.70 * convertBitsToUnitDouble(hashY);
                const double jitterZ = 0.15 + 0.70 * convertBitsToUnitDouble(hashZ);
                const double deltaX = static_cast<double>(offsetX) + jitterX - fractionX;
                const double deltaY = static_cast<double>(offsetY) + jitterY - fractionY;
                const double deltaZ = static_cast<double>(offsetZ) + jitterZ - fractionZ;
                const double squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                if (squaredDistance < nearestSquaredDistance) {
                    secondNearestSquaredDistance = nearestSquaredDistance;
                    nearestSquaredDistance = squaredDistance;
                } else if (squaredDistance < secondNearestSquaredDistance) {
                    secondNearestSquaredDistance = squaredDistance;
                }
            }
        }
    }
    const double edgeDelta = std::sqrt(secondNearestSquaredDistance) - std::sqrt(nearestSquaredDistance);
    return std::clamp(edgeDelta, 0.0, 1.0);
}

// Smooth deterministic 3D trilinear value noise in [-1, 1] for subtle bathymetric bed micro-relief.
[[nodiscard]] inline double evaluateSmoothLatticeNoiseSigned(const core::Vector3Double& positionMeters,
                                                             double cellScaleMeters,
                                                             std::uint64_t planetSeed) noexcept {
    if (!(cellScaleMeters > 0.0) || !std::isfinite(positionMeters.coordinateX) ||
        !std::isfinite(positionMeters.coordinateY) || !std::isfinite(positionMeters.coordinateZ)) {
        return 0.0;
    }
    const double scaledX = positionMeters.coordinateX / cellScaleMeters;
    const double scaledY = positionMeters.coordinateY / cellScaleMeters;
    const double scaledZ = positionMeters.coordinateZ / cellScaleMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double fractionX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double fractionY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double fractionZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);
    const double smoothX = fractionX * fractionX * (3.0 - 2.0 * fractionX);
    const double smoothY = fractionY * fractionY * (3.0 - 2.0 * fractionY);
    const double smoothZ = fractionZ * fractionZ * (3.0 - 2.0 * fractionZ);
    const auto cornerValue = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept -> double {
        return 2.0 * convertBitsToUnitDouble(
                         hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, planetSeed)) -
               1.0;
    };
    const auto mixScalar = [](double first, double second, double weight) noexcept {
        return first + weight * (second - first);
    };
    const double blendX00 = mixScalar(cornerValue(0, 0, 0), cornerValue(1, 0, 0), smoothX);
    const double blendX10 = mixScalar(cornerValue(0, 1, 0), cornerValue(1, 1, 0), smoothX);
    const double blendX01 = mixScalar(cornerValue(0, 0, 1), cornerValue(1, 0, 1), smoothX);
    const double blendX11 = mixScalar(cornerValue(0, 1, 1), cornerValue(1, 1, 1), smoothX);
    return mixScalar(mixScalar(blendX00, blendX10, smoothY), mixScalar(blendX01, blendX11, smoothY), smoothZ);
}

// Data-driven mineral linear albedo mixture from conserved column lithology fractions.
[[nodiscard]] inline glm::vec3 evaluateDataDrivenLithologyAlbedoRgb(double basaltFraction, double felsicFraction,
                                                                    double carbonateFraction,
                                                                    double biogenicCarbonateFraction) noexcept {
    const double clampedBasalt = sanitizeClampedUnitDouble(basaltFraction);
    const double clampedFelsic = sanitizeClampedUnitDouble(felsicFraction);
    const double clampedCarbonate = sanitizeClampedUnitDouble(carbonateFraction);
    const double clampedBiogenic =
        std::min(sanitizeClampedUnitDouble(biogenicCarbonateFraction),
                 std::max(clampedCarbonate, sanitizeClampedUnitDouble(biogenicCarbonateFraction)));
    const double nonBiogenicCarbonate = std::max(0.0, clampedCarbonate - clampedBiogenic);
    const double totalWeight = clampedBasalt + clampedFelsic + nonBiogenicCarbonate + clampedBiogenic;
    if (!(totalWeight > 1.0e-6)) {
        return maficCrustLinearAlbedoRgb;
    }
    const double inverseTotal = 1.0 / totalWeight;
    const glm::vec3 blended =
        maficCrustLinearAlbedoRgb * static_cast<float>(clampedBasalt * inverseTotal) +
        felsicCrustLinearAlbedoRgb * static_cast<float>(clampedFelsic * inverseTotal) +
        carbonateCrustLinearAlbedoRgb * static_cast<float>(nonBiogenicCarbonate * inverseTotal) +
        biogenicCarbonateSeabedLinearAlbedoRgb * static_cast<float>(clampedBiogenic * inverseTotal);
    return sanitizeLinearAlbedoRgb(blended);
}

} // namespace derivean::engine::terrainArchetypes::detail
