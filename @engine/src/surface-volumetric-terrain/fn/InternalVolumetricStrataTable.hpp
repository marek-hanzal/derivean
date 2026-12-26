#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

inline constexpr double volumetricStrataTableStepMeters = 0.125;
inline constexpr double volumetricStrataTableInverseStep = 1.0 / volumetricStrataTableStepMeters;
inline constexpr std::size_t volumetricStrataTableMaximumEntries = 256U;

struct StratigraphicTableEntry {
    float rawWave = 0.0f;
    float laminaWave = 0.0f;
    float rawDerivative = 0.0f;
};

// Aperiodic alternating resistant-caprock / weak-shale formation sequence with irregular variable bed thickness
// (monotonic thickness warp + per-bed resistance hash) and exact analytical vertical derivative: avoids periodic
// horizontal contour staircases while guaranteeing real caprock overhangs and flat walkable rock benches on cliffs.
[[nodiscard]] inline StratigraphicWaveSample evaluateAlternatingFormationWaveWithDerivative(
    double coordinateMeters, double meanBedMeters, double stepGain, std::uint64_t seed) noexcept {
    const double safeBed = std::max(meanBedMeters, 0.5);
    const StratigraphicWaveSample warp =
        evaluateStratigraphicWaveWithDerivative(coordinateMeters, 2.6 * safeBed, seed ^ 0x9E3779B97F4A7C15ULL, 1.0);
    const double warpScale = 0.34 * safeBed;
    const double warpedCoordinate = coordinateMeters + warpScale * warp.value;
    const double warpedSlope = std::max(0.25, 1.0 + warpScale * warp.derivativePerMeter);
    const double inverseBed = 1.0 / safeBed;
    const double scaled = warpedCoordinate * inverseBed;
    const double floorCoordinate = std::floor(scaled);
    const double localFraction = scaled - floorCoordinate;
    const auto baseLayerIndex = static_cast<std::int64_t>(floorCoordinate);
    const auto bedValue = [&](std::int64_t layerIndex) noexcept {
        const double polarity = (layerIndex & 1LL) == 0LL ? 1.0 : -1.0;
        const double strength =
            0.58 + 0.42 * std::abs(surfaceExplorer::detail::fluvial::hashStratigraphicLayerValue(layerIndex, seed));
        return polarity * strength;
    };
    const double lowerValue = bedValue(baseLayerIndex);
    const double upperValue = bedValue(baseLayerIndex + 1LL);
    const SteppedQuinticTransition transition = evaluateSteppedQuinticTransition(localFraction, stepGain);
    const double delta = upperValue - lowerValue;
    return StratigraphicWaveSample{
        .value = lowerValue + transition.value * delta,
        .derivativePerMeter = delta * transition.derivative * inverseBed * warpedSlope,
    };
}

// Aperiodic nonlinear caprock-bench transfer: sharpens competent caprock overhangs and recessed shale alcoves
// without introducing any fixed-period horizontal contour staircase wave.
[[nodiscard]] inline double shapeAperiodicStratigraphicWave(double biasedWave) noexcept {
    const double clamped = std::clamp(biasedWave, -1.25, 1.25);
    return std::clamp(clamped + 0.34 * (clamped * clamped * clamped - 0.35 * clamped), -1.25, 1.25);
}

[[nodiscard]] inline double shapeAperiodicStratigraphicSlope(double biasedWave, double rawDerivative) noexcept {
    const double clamped = std::clamp(biasedWave, -1.25, 1.25);
    return rawDerivative * (1.0 + 0.34 * (3.0 * clamped * clamped - 0.35));
}

// Global 0.125 m-snapped 1D stratigraphic profile table built once per brick (~100 entries, ~2 us).
// Because sample coordinates are snapped to exact power-of-two global multiples of 0.125 m, adjacent horizontal and
// vertical bricks share bit-identical table values across every seam while cutting 18^3 corner evaluations by ~10x.
struct StratigraphicWaveTable {
    std::int64_t baseGridIndex = 0;
    std::size_t entryCount = 0U;
    std::array<StratigraphicTableEntry, volumetricStrataTableMaximumEntries> entries{};
    bool valid = false;

    void build(double minimumCoordinateMeters, double maximumCoordinateMeters, std::uint64_t planetSeed) noexcept {
        valid = false;
        const auto startIndex =
            static_cast<std::int64_t>(std::floor(minimumCoordinateMeters * volumetricStrataTableInverseStep)) - 1;
        const auto endIndex =
            static_cast<std::int64_t>(std::ceil(maximumCoordinateMeters * volumetricStrataTableInverseStep)) + 1;
        if (endIndex <= startIndex) {
            return;
        }
        const auto requiredEntries = static_cast<std::size_t>(endIndex - startIndex + 1);
        if (requiredEntries > volumetricStrataTableMaximumEntries) {
            return;
        }
        baseGridIndex = startIndex;
        entryCount = requiredEntries;
        for (std::size_t slot = 0U; slot < requiredEntries; ++slot) {
            const double coordinate =
                static_cast<double>(startIndex + static_cast<std::int64_t>(slot)) * volumetricStrataTableStepMeters;
            const StratigraphicWaveSample majorWave = evaluateAlternatingFormationWaveWithDerivative(
                coordinate, 3.8, 3.0, planetSeed ^ 0x4A19C3E7B5D20111ULL);
            const StratigraphicWaveSample mediumWave =
                evaluateStratigraphicWaveWithDerivative(coordinate, 7.6, planetSeed ^ 0x8F2B6D14E39A0222ULL, 1.6);
            const StratigraphicWaveSample laminaWave =
                evaluateStratigraphicWaveWithDerivative(coordinate, 1.8, planetSeed ^ 0xC5E17A89043F0333ULL, 1.0);
            const double rawWave = 0.58 * majorWave.value + 0.30 * mediumWave.value + 0.12 * laminaWave.value;
            const double rawDerivative = 0.58 * majorWave.derivativePerMeter + 0.30 * mediumWave.derivativePerMeter +
                                         0.12 * laminaWave.derivativePerMeter;
            entries[slot] = StratigraphicTableEntry{
                .rawWave = static_cast<float>(rawWave),
                .laminaWave = static_cast<float>(laminaWave.value),
                .rawDerivative = static_cast<float>(rawDerivative),
            };
        }
        valid = true;
    }

    [[nodiscard]] StratigraphicTableEntry sample(double coordinateMeters) const noexcept {
        const double scaled = coordinateMeters * volumetricStrataTableInverseStep - static_cast<double>(baseGridIndex);
        const double clamped = std::clamp(scaled, 0.0, static_cast<double>(entryCount - 1U));
        const auto lowerIndex = std::min<std::size_t>(static_cast<std::size_t>(clamped), entryCount - 2U);
        const float fraction = static_cast<float>(clamped - static_cast<double>(lowerIndex));
        const StratigraphicTableEntry& lower = entries[lowerIndex];
        const StratigraphicTableEntry& upper = entries[lowerIndex + 1U];
        return StratigraphicTableEntry{
            .rawWave = lower.rawWave + fraction * (upper.rawWave - lower.rawWave),
            .laminaWave = lower.laminaWave + fraction * (upper.laminaWave - lower.laminaWave),
            .rawDerivative = lower.rawDerivative + fraction * (upper.rawDerivative - lower.rawDerivative),
        };
    }

    [[nodiscard]] double sampleCombinedWave(double coordinateMeters, double compositionBias) const noexcept {
        const double scaled = coordinateMeters * volumetricStrataTableInverseStep - static_cast<double>(baseGridIndex);
        const double clamped = std::clamp(scaled, 0.0, static_cast<double>(entryCount - 1U));
        const auto lowerIndex = std::min<std::size_t>(static_cast<std::size_t>(clamped), entryCount - 2U);
        const float fraction = static_cast<float>(clamped - static_cast<double>(lowerIndex));
        const StratigraphicTableEntry& lower = entries[lowerIndex];
        const StratigraphicTableEntry& upper = entries[lowerIndex + 1U];
        const double rawWave =
            static_cast<double>(lower.rawWave + fraction * (upper.rawWave - lower.rawWave)) + compositionBias;
        return shapeAperiodicStratigraphicWave(rawWave);
    }
};

// Analytical 3D gradient of evaluateAngularTalusRubbleField for zero-extra-evaluation Hermite normals.
[[nodiscard]] inline glm::dvec3 evaluateAngularTalusRubbleGradient(glm::dvec3 pointMeters,
                                                                   std::uint64_t seed) noexcept {
    const double phaseOne = static_cast<double>(seed & 0xFFFFULL) * 0.0001;
    const double phaseTwo = static_cast<double>((seed >> 16U) & 0xFFFFULL) * 0.0001;
    const double angleOne = 1.15 * pointMeters.x + 0.85 * pointMeters.y - 0.95 * pointMeters.z + phaseOne;
    const double angleTwo = -0.90 * pointMeters.x + 1.05 * pointMeters.y + 1.10 * pointMeters.z + phaseTwo;
    const double sineOne = fastVolumetricSineRadians(angleOne);
    const double sineTwo = fastVolumetricSineRadians(angleTwo);
    const double cosineOne = fastVolumetricCosineRadians(angleOne);
    const double cosineTwo = fastVolumetricCosineRadians(angleTwo);
    const double facet = std::clamp(1.0 - 0.5 * (std::abs(sineOne) + std::abs(sineTwo)), 0.0, 1.0);
    const double signOne = sineOne >= 0.0 ? 1.0 : -1.0;
    const double signTwo = sineTwo >= 0.0 ? 1.0 : -1.0;
    const glm::dvec3 gradientWaveOne = signOne * cosineOne * glm::dvec3{1.15, 0.85, -0.95};
    const glm::dvec3 gradientWaveTwo = signTwo * cosineTwo * glm::dvec3{-0.90, 1.05, 1.10};
    return (-facet) * (gradientWaveOne + gradientWaveTwo);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
