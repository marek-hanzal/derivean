#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalHighwayMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalSubBedLookupTable.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct IrregularSubBedModulationSample {
    float finalHardness = 0.5f;
    float finalBrittleness = 0.5f;
    float stratigraphicBandPhase = 0.5f;
    glm::vec3 finalAlbedoRgb{0.5f, 0.5f, 0.5f};
    float finalRoughness = 0.8f;
};

// Pure Pass-2 sub-strata operator: maps stratigraphic height through strictly monotonic incommensurate harmonics into
// a 1 KB LUT of uneven physical sub-beds with C1 contact smoothing and parting-seam optical modulation.
[[nodiscard]] inline IrregularSubBedModulationSample evaluateIrregularSubBedModulation(
    double stratigraphicHeightMeters, double baseHardness, double baseBrittleness, const glm::vec3& baseAlbedoRgb,
    float baseRoughness, const PreparedGeologicalColumnStack& preparedColumn,
    const PreparedGeologicalRecipeConstants& constants, bool computeOptics,
    const PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseGoldenRatio = 0.6180339887498949;
    constexpr double squareRootOfTwo = 1.4142135623730951;
    constexpr double beddingBoundaryHalfBand = 0.08;

    double phaseOffsetPrimary = 0.0;
    double phaseOffsetSecondary = 0.0;
    const SubBedLookupEntry* subBedLookupTable = nullptr;
    if (columnInvariants != nullptr && columnInvariants->subBedTable != nullptr) {
        phaseOffsetPrimary = columnInvariants->strataPhasePrimary;
        phaseOffsetSecondary = columnInvariants->strataPhaseSecondary;
        subBedLookupTable = columnInvariants->subBedTable;
    } else {
        const std::uint64_t strataSeed = preparedColumn.strataSeed != 0U
                                             ? preparedColumn.strataSeed
                                             : mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x53545241544132ULL);
        phaseOffsetPrimary = preparedColumn.strataSeed != 0U ? preparedColumn.strataPhasePrimary
                                                             : twoPi * convertBitsToUnitDouble(strataSeed);
        phaseOffsetSecondary = preparedColumn.strataSeed != 0U
                                   ? preparedColumn.strataPhaseSecondary
                                   : twoPi * convertBitsToUnitDouble(mixSplitMix64Bits(strataSeed));
        subBedLookupTable = acquireSubBedLookupTable(strataSeed).data();
    }

    const double normalizedHeight = stratigraphicHeightMeters * constants.inverseSubStrataScaleMeters;
    double primaryHarmonicSine = 0.0;
    double secondaryHarmonicSine = 0.0;
    evaluatePairSineHighway(inverseGoldenRatio * normalizedHeight + phaseOffsetPrimary,
                            squareRootOfTwo * normalizedHeight + phaseOffsetSecondary, primaryHarmonicSine,
                            secondaryHarmonicSine);
    const double irregularBedCoordinate =
        normalizedHeight + constants.thicknessVariance * (0.58 * primaryHarmonicSine + 0.36 * secondaryHarmonicSine);
    const double bedFloor = std::floor(irregularBedCoordinate);
    const std::int64_t bedIndex = static_cast<std::int64_t>(bedFloor);
    const double bedPhase = std::clamp(irregularBedCoordinate - bedFloor, 0.0, 1.0);

    const SubBedLookupEntry currentBed = subBedLookupTable[static_cast<std::size_t>(bedIndex) & subBedLookupIndexMask];
    double smoothedHardnessDelta = static_cast<double>(currentBed.hardnessDelta);
    double smoothedTintDelta = static_cast<double>(currentBed.tintDelta);
    if (bedPhase < beddingBoundaryHalfBand) {
        const SubBedLookupEntry lowerBed =
            subBedLookupTable[static_cast<std::size_t>(bedIndex - 1) & subBedLookupIndexMask];
        const double boundaryWeight = evaluateHermiteSmoothStep(0.0, beddingBoundaryHalfBand, bedPhase);
        smoothedHardnessDelta = std::lerp(0.5 * (static_cast<double>(lowerBed.hardnessDelta) + smoothedHardnessDelta),
                                          smoothedHardnessDelta, boundaryWeight);
        if (computeOptics) {
            smoothedTintDelta = std::lerp(0.5 * (static_cast<double>(lowerBed.tintDelta) + smoothedTintDelta),
                                          smoothedTintDelta, boundaryWeight);
        }
    } else if (bedPhase > 1.0 - beddingBoundaryHalfBand) {
        const SubBedLookupEntry upperBed =
            subBedLookupTable[static_cast<std::size_t>(bedIndex + 1) & subBedLookupIndexMask];
        const double boundaryWeight = evaluateHermiteSmoothStep(1.0 - beddingBoundaryHalfBand, 1.0, bedPhase);
        smoothedHardnessDelta =
            std::lerp(smoothedHardnessDelta,
                      0.5 * (smoothedHardnessDelta + static_cast<double>(upperBed.hardnessDelta)), boundaryWeight);
        if (computeOptics) {
            smoothedTintDelta = std::lerp(
                smoothedTintDelta, 0.5 * (smoothedTintDelta + static_cast<double>(upperBed.tintDelta)), boundaryWeight);
        }
    }

    const double centerAffinity = 1.0 - std::min(1.0, 2.0 * std::abs(baseHardness - 0.5));
    const double subBedHardnessAmplitude = (0.12 + 0.22 * centerAffinity) * constants.hardnessContrast;
    const double finalHardness = std::clamp(0.5 + (baseHardness - 0.5) * constants.hardnessContrast +
                                                subBedHardnessAmplitude * smoothedHardnessDelta,
                                            0.02, 0.98);

    const double brittlenessCenterAffinity = 1.0 - std::min(1.0, 2.0 * std::abs(baseBrittleness - 0.5));
    const double subBedBrittlenessAmplitude = (0.08 + 0.18 * brittlenessCenterAffinity) * constants.brittlenessContrast;
    const double finalBrittleness = std::clamp(0.5 + (baseBrittleness - 0.5) * constants.brittlenessContrast +
                                                   subBedBrittlenessAmplitude * smoothedHardnessDelta,
                                               0.0, 1.0);
    if (!computeOptics) {
        return IrregularSubBedModulationSample{
            .finalHardness = static_cast<float>(finalHardness),
            .finalBrittleness = static_cast<float>(finalBrittleness),
            .stratigraphicBandPhase = static_cast<float>(bedPhase),
            .finalAlbedoRgb = baseAlbedoRgb,
            .finalRoughness = baseRoughness,
        };
    }

    const double distanceToParting = std::min(bedPhase, 1.0 - bedPhase);
    const float partingDarkening =
        static_cast<float>(1.0 - 0.18 * (1.0 - evaluateHermiteSmoothStep(0.0, 0.06, distanceToParting)));
    const float hardnessLightnessFactor = static_cast<float>(0.90 + 0.22 * finalHardness + 0.08 * smoothedTintDelta);
    const glm::vec3 warmCoolMultiplier{
        1.0f + static_cast<float>(0.08 * smoothedTintDelta),
        1.0f + static_cast<float>(0.02 * smoothedTintDelta),
        1.0f - static_cast<float>(0.06 * smoothedTintDelta),
    };
    const glm::vec3 finalAlbedoRgb = glm::clamp(
        sanitizeLinearAlbedoRgb(baseAlbedoRgb * warmCoolMultiplier * (hardnessLightnessFactor * partingDarkening)),
        glm::vec3{0.02f}, glm::vec3{0.94f});
    const float finalRoughness =
        std::clamp(baseRoughness + static_cast<float>(0.06 * (1.0 - finalHardness)), 0.12f, 0.98f);

    return IrregularSubBedModulationSample{
        .finalHardness = static_cast<float>(finalHardness),
        .finalBrittleness = static_cast<float>(finalBrittleness),
        .stratigraphicBandPhase = static_cast<float>(bedPhase),
        .finalAlbedoRgb = finalAlbedoRgb,
        .finalRoughness = finalRoughness,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
