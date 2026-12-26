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
    float shelfWave = 0.0f;
    float laminaWave = 0.0f;
    float combinedDerivative = 0.0f;
};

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
        constexpr double shelfFrequency = (2.0 * std::numbers::pi) / 3.4;
        constexpr double cosineHalf = 0.8775825618903728;
        constexpr double sineHalf = 0.4794255386042030;
        for (std::size_t slot = 0U; slot < requiredEntries; ++slot) {
            const double coordinate =
                static_cast<double>(startIndex + static_cast<std::int64_t>(slot)) * volumetricStrataTableStepMeters;
            const StratigraphicWaveSample majorWave =
                evaluateStratigraphicWaveWithDerivative(coordinate, 9.5, planetSeed ^ 0x4A19C3E7B5D20111ULL);
            const StratigraphicWaveSample mediumWave =
                evaluateStratigraphicWaveWithDerivative(coordinate, 3.2, planetSeed ^ 0x8F2B6D14E39A0222ULL);
            const StratigraphicWaveSample laminaWave =
                evaluateStratigraphicWaveWithDerivative(coordinate, 1.05, planetSeed ^ 0xC5E17A89043F0333ULL);
            const double rawWave = 0.48 * majorWave.value + 0.36 * mediumWave.value + 0.16 * laminaWave.value;
            const double rawDerivative = 0.48 * majorWave.derivativePerMeter + 0.36 * mediumWave.derivativePerMeter +
                                         0.16 * laminaWave.derivativePerMeter;
            const double warpedPhase = coordinate * shelfFrequency + 1.35 * majorWave.value;
            const double sinePhase = fastVolumetricSineRadians(warpedPhase);
            const double cosinePhase = fastVolumetricCosineRadians(warpedPhase);
            const double sineDouble = 2.0 * sinePhase * cosinePhase;
            const double cosineDouble = cosinePhase * cosinePhase - sinePhase * sinePhase;
            const double shelfWave = sinePhase + 0.28 * (sineDouble * cosineHalf - cosineDouble * sineHalf);
            const double shelfDerivative = (cosinePhase + 0.56 * (cosineDouble * cosineHalf + sineDouble * sineHalf)) *
                                           (shelfFrequency + 1.35 * majorWave.derivativePerMeter);
            entries[slot] = StratigraphicTableEntry{
                .rawWave = static_cast<float>(rawWave),
                .shelfWave = static_cast<float>(shelfWave),
                .laminaWave = static_cast<float>(laminaWave.value),
                .combinedDerivative = static_cast<float>(0.55 * rawDerivative + 0.45 * shelfDerivative),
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
            .shelfWave = lower.shelfWave + fraction * (upper.shelfWave - lower.shelfWave),
            .laminaWave = lower.laminaWave + fraction * (upper.laminaWave - lower.laminaWave),
            .combinedDerivative =
                lower.combinedDerivative + fraction * (upper.combinedDerivative - lower.combinedDerivative),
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
        const double shelfWave = static_cast<double>(lower.shelfWave + fraction * (upper.shelfWave - lower.shelfWave));
        return std::clamp(0.55 * rawWave + 0.45 * shelfWave, -1.25, 1.25);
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
