#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalFastWaveMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicWaveletOctaveSample {
    double signedWave = 0.0;
    double crossSlopeGradientPerMeter = 0.0;
};

// Zero-lever-arm 3D variance-normalized C1 fall-line-aligned erosional gully/buttress wavelet octave
// (inspired by Cordonnier et al. 2016, Genevaux et al. 2013 & de Carpentier & Bidarra 2009; docs/credits.md).
template <bool ComputeCrossSlopeDerivative = true>
[[nodiscard]] inline OrogenicWaveletOctaveSample evaluateFallLineGullyWaveletOctave(
    const core::Vector3Double& sphereSurfaceMeters, const core::Vector3Double& contourUnitTangent,
    const core::Vector3Double& uphillUnitTangent, double cellScaleMeters, double cyclesPerCell,
    std::uint64_t seed) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double maximumHalfTiltTangent = 0.12057965184562295; // tan(0.24 / 2)
    const double inverseScale = 1.0 / cellScaleMeters;
    const double scaledX = sphereSurfaceMeters.coordinateX * inverseScale;
    const double scaledY = sphereSurfaceMeters.coordinateY * inverseScale;
    const double scaledZ = sphereSurfaceMeters.coordinateZ * inverseScale;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto baseX = static_cast<std::int64_t>(floorX);
    const auto baseY = static_cast<std::int64_t>(floorY);
    const auto baseZ = static_cast<std::int64_t>(floorZ);
    const double localX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double localY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double localZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);

    const double smoothX = localX * localX * (3.0 - 2.0 * localX);
    const double smoothY = localY * localY * (3.0 - 2.0 * localY);
    const double smoothZ = localZ * localZ * (3.0 - 2.0 * localZ);
    const std::array<double, 2U> weightX{1.0 - smoothX, smoothX};
    const std::array<double, 2U> weightY{1.0 - smoothY, smoothY};
    const std::array<double, 2U> weightZ{1.0 - smoothZ, smoothZ};

    const double sumSquaredWeights = (weightX[0U] * weightX[0U] + weightX[1U] * weightX[1U]) *
                                     (weightY[0U] * weightY[0U] + weightY[1U] * weightY[1U]) *
                                     (weightZ[0U] * weightZ[0U] + weightZ[1U] * weightZ[1U]);
    const double inverseWeightLength = 1.0 / std::sqrt(std::max(sumSquaredWeights, 1.0e-12));

    const double baseAcross = localX * contourUnitTangent.coordinateX + localY * contourUnitTangent.coordinateY +
                              localZ * contourUnitTangent.coordinateZ;
    const double baseAlong = localX * uphillUnitTangent.coordinateX + localY * uphillUnitTangent.coordinateY +
                             localZ * uphillUnitTangent.coordinateZ;
    const double baseAngularFrequency = twoPi * cyclesPerCell;

    double waveSum = 0.0;
    double crossSlopeDerivativeSum = 0.0;
    for (std::int64_t offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const double acrossAfterZ = offsetZ == 0 ? baseAcross : (baseAcross - contourUnitTangent.coordinateZ);
        const double alongAfterZ = offsetZ == 0 ? baseAlong : (baseAlong - uphillUnitTangent.coordinateZ);
        const double sliceWeight = weightZ[static_cast<std::size_t>(offsetZ)] * inverseWeightLength;
        for (std::int64_t offsetY = 0; offsetY <= 1; ++offsetY) {
            const double acrossAfterY = offsetY == 0 ? acrossAfterZ : (acrossAfterZ - contourUnitTangent.coordinateY);
            const double alongAfterY = offsetY == 0 ? alongAfterZ : (alongAfterZ - uphillUnitTangent.coordinateY);
            const double planeWeight = weightY[static_cast<std::size_t>(offsetY)] * sliceWeight;
            for (std::int64_t offsetX = 0; offsetX <= 1; ++offsetX) {
                const double normalizedWeight = weightX[static_cast<std::size_t>(offsetX)] * planeWeight;
                if (!(normalizedWeight > 1.0e-6)) {
                    continue;
                }
                const std::uint64_t hashZero =
                    hashLatticeCoordinates(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed);
                const std::uint64_t hashOne = mixSplitMix64Bits(hashZero ^ 0x517CC1B727220A95ULL);
                const std::uint64_t hashTwo = mixSplitMix64Bits(hashOne ^ 0x2545F4914F6CDD1DULL);
                const double phaseOffsetRadians = twoPi * convertBitsToUnitDouble(hashZero);
                const double tiltSlope = maximumHalfTiltTangent * (2.0 * convertBitsToUnitDouble(hashOne) - 1.0);
                const double tiltSlopeSquared = tiltSlope * tiltSlope;
                const double inverseTiltScale = 1.0 / (1.0 + tiltSlopeSquared);
                const double cosineTilt = (1.0 - tiltSlopeSquared) * inverseTiltScale;
                const double sineTilt = (2.0 * tiltSlope) * inverseTiltScale;
                const double frequencyScale = 0.88 + 0.24 * convertBitsToUnitDouble(hashTwo);

                const double acrossCoordinate =
                    offsetX == 0 ? acrossAfterY : (acrossAfterY - contourUnitTangent.coordinateX);
                const double alongCoordinate =
                    offsetX == 0 ? alongAfterY : (alongAfterY - uphillUnitTangent.coordinateX);
                const double tiltedAcross = acrossCoordinate * cosineTilt + 0.30 * alongCoordinate * sineTilt;
                const double angularFrequency = baseAngularFrequency * frequencyScale;
                const double wavePhase = angularFrequency * tiltedAcross + phaseOffsetRadians;
                if constexpr (ComputeCrossSlopeDerivative) {
                    double sinePhase = 0.0;
                    double cosinePhase = 0.0;
                    evaluateFastSineCosineRadians(wavePhase, sinePhase, cosinePhase);
                    waveSum += normalizedWeight * cosinePhase;
                    crossSlopeDerivativeSum +=
                        normalizedWeight * (-angularFrequency * cosineTilt * inverseScale) * sinePhase;
                } else {
                    waveSum += normalizedWeight * evaluateFastCosineRadians(wavePhase);
                }
            }
        }
    }

    const double compressedWave = evaluateFastHyperbolicTangent(0.88 * waveSum);
    const double compressionDerivative =
        ComputeCrossSlopeDerivative ? (0.88 * (1.0 - compressedWave * compressedWave)) : 0.0;
    return OrogenicWaveletOctaveSample{
        .signedWave = compressedWave,
        .crossSlopeGradientPerMeter = compressionDerivative * crossSlopeDerivativeSum,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
