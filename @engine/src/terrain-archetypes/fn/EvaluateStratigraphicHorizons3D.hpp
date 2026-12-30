// Cohesive owner (271 lines): Pass 2 horizon lookup, smooth dual-contact thin-bed transitions, and 1 KB LUT sub-bed
// evaluation.
#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalSubBedLookupTable.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes {
namespace detail {

[[nodiscard]] inline double computeHorizonContactWidthMeters(float basalUnconformitySharpness) noexcept {
    return std::clamp(0.45 * (1.0 - 0.85 * static_cast<double>(basalUnconformitySharpness)), 0.04, 0.45);
}

} // namespace detail

// Pass 2: Maps warped 3D stratigraphic height into authoritative SharedColumnHorizonProfile horizons plus strictly
// monotonic uneven physical sub-bedding laminations (variable bed thickness, C1 smooth across contacts & thin beds).
[[nodiscard]] inline StratigraphicHorizonSample evaluateStratigraphicHorizons3DPrepared(
    const StratigraphicWarpSample& warpSample, const PreparedGeologicalColumnStack& preparedColumn,
    const detail::PreparedGeologicalRecipeConstants& constants, bool computeOptics = true,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseGoldenRatio = 0.6180339887498949;
    constexpr double squareRootOfTwo = 1.4142135623730951;
    constexpr double beddingBoundaryHalfBand = 0.08;

    const SharedColumnHorizonProfile* profile = preparedColumn.horizonProfile;
    const std::size_t horizonCount = profile != nullptr ? std::min(static_cast<std::size_t>(profile->horizonCount),
                                                                   maximumPreparedGeologicalHorizons)
                                                        : 0U;
    if (horizonCount == 0U) {
        const auto& defaultRow = geologicalConstituentPropertyTable[geologicalConstituentIndexCrystallineMafic];
        return StratigraphicHorizonSample{
            .layerHardness = defaultRow.intrinsicHardness,
            .layerBrittleness = defaultRow.intrinsicBrittleness,
            .dominantHorizonIndex = 0U,
            .primaryMatterClass = defaultRow.volumetricMatterClass,
            .secondaryMatterClass = defaultRow.volumetricMatterClass,
            .secondaryMatterBlend = 0.0f,
            .linearAlbedoRgb = defaultRow.linearAlbedoRgb,
            .roughness = defaultRow.roughness,
            .stratigraphicBandPhase = 0.5f,
        };
    }

    const double stratigraphicReferenceDatumMeters =
        preparedColumn.baseMacroElevationMeters + constants.stratigraphicReferenceTopOffsetMeters;
    const double clampedLookupDepthMeters =
        std::max(0.0, stratigraphicReferenceDatumMeters - warpSample.stratigraphicHeightMeters);

    std::size_t activeSlotIndex = horizonCount - 1U;
    for (std::size_t slotIndex = 0U; slotIndex < horizonCount; ++slotIndex) {
        const auto& candidateHorizon = profile->horizons[slotIndex];
        const double horizonBottomDepthMeters =
            candidateHorizon.horizonTopDepthMeters + candidateHorizon.thicknessMeters;
        if (clampedLookupDepthMeters < horizonBottomDepthMeters || slotIndex + 1U == horizonCount) {
            activeSlotIndex = slotIndex;
            break;
        }
    }

    const PreparedGeologicalHorizon& activeHorizon = profile->horizons[activeSlotIndex];
    std::uint8_t secondaryMatterClass = activeHorizon.matterClass;
    float secondaryMatterBlend = 0.0f;
    double baseHardness = static_cast<double>(activeHorizon.hardness);
    double baseBrittleness = static_cast<double>(activeHorizon.brittleness);
    glm::vec3 baseAlbedoRgb = activeHorizon.linearAlbedoRgb;
    float baseRoughness = activeHorizon.roughness;

    // Smooth C1 contact transitions across both lower and upper boundaries using each contact's own basal sharpness
    // so thin beds (thickness < upperWidth + lowerWidth) blend smoothly without if/else-if step discontinuities.
    const double localDepthInHorizonMeters =
        std::max(0.0, clampedLookupDepthMeters - activeHorizon.horizonTopDepthMeters);
    const double remainingToBottomMeters =
        std::max(0.0, (activeHorizon.horizonTopDepthMeters + activeHorizon.thicknessMeters) - clampedLookupDepthMeters);
    double blendToLower = 0.0;
    double blendToUpper = 0.0;
    if (activeSlotIndex + 1U < horizonCount) {
        const double lowerContactWidthMeters =
            detail::computeHorizonContactWidthMeters(activeHorizon.basalUnconformitySharpness);
        if (remainingToBottomMeters < lowerContactWidthMeters) {
            blendToLower =
                0.5 * (1.0 - detail::evaluateHermiteSmoothStep(0.0, lowerContactWidthMeters, remainingToBottomMeters));
        }
    }
    if (activeSlotIndex > 0U) {
        const PreparedGeologicalHorizon& upperHorizon = profile->horizons[activeSlotIndex - 1U];
        const double upperContactWidthMeters =
            detail::computeHorizonContactWidthMeters(upperHorizon.basalUnconformitySharpness);
        if (localDepthInHorizonMeters < upperContactWidthMeters) {
            blendToUpper = 0.5 * (1.0 - detail::evaluateHermiteSmoothStep(0.0, upperContactWidthMeters,
                                                                          localDepthInHorizonMeters));
        }
    }
    const double combinedNeighborBlend = blendToLower + blendToUpper;
    if (combinedNeighborBlend > 1.0e-7) {
        if (combinedNeighborBlend > 1.0) {
            const double inverseSum = 1.0 / combinedNeighborBlend;
            blendToLower *= inverseSum;
            blendToUpper *= inverseSum;
        }
        const double activeWeight = std::max(0.0, 1.0 - blendToLower - blendToUpper);
        const PreparedGeologicalHorizon& lowerHorizon =
            activeSlotIndex + 1U < horizonCount ? profile->horizons[activeSlotIndex + 1U] : activeHorizon;
        const PreparedGeologicalHorizon& upperHorizon =
            activeSlotIndex > 0U ? profile->horizons[activeSlotIndex - 1U] : activeHorizon;
        baseHardness = activeWeight * static_cast<double>(activeHorizon.hardness) +
                       blendToLower * static_cast<double>(lowerHorizon.hardness) +
                       blendToUpper * static_cast<double>(upperHorizon.hardness);
        baseBrittleness = activeWeight * static_cast<double>(activeHorizon.brittleness) +
                          blendToLower * static_cast<double>(lowerHorizon.brittleness) +
                          blendToUpper * static_cast<double>(upperHorizon.brittleness);
        if (computeOptics) {
            const float activeWeightFloat = static_cast<float>(activeWeight);
            const float lowerWeightFloat = static_cast<float>(blendToLower);
            const float upperWeightFloat = static_cast<float>(blendToUpper);
            baseAlbedoRgb = activeHorizon.linearAlbedoRgb * activeWeightFloat +
                            lowerHorizon.linearAlbedoRgb * lowerWeightFloat +
                            upperHorizon.linearAlbedoRgb * upperWeightFloat;
            baseRoughness = activeHorizon.roughness * activeWeightFloat + lowerHorizon.roughness * lowerWeightFloat +
                            upperHorizon.roughness * upperWeightFloat;
            if (blendToLower >= blendToUpper) {
                secondaryMatterClass = lowerHorizon.matterClass;
                secondaryMatterBlend = lowerWeightFloat;
            } else {
                secondaryMatterClass = upperHorizon.matterClass;
                secondaryMatterBlend = upperWeightFloat;
            }
        }
    }

    // Strictly monotonic irregular sub-strata coordinate warp (incommensurate harmonics -> 4:1 variable bed thickness).
    double phaseOffsetPrimary = 0.0;
    double phaseOffsetSecondary = 0.0;
    const detail::SubBedLookupEntry* subBedLookupTable = nullptr;
    if (columnInvariants != nullptr && columnInvariants->subBedTable != nullptr) {
        phaseOffsetPrimary = columnInvariants->strataPhasePrimary;
        phaseOffsetSecondary = columnInvariants->strataPhaseSecondary;
        subBedLookupTable = columnInvariants->subBedTable;
    } else {
        const std::uint64_t strataSeed =
            preparedColumn.strataSeed != 0U
                ? preparedColumn.strataSeed
                : detail::mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x53545241544132ULL);
        phaseOffsetPrimary = preparedColumn.strataSeed != 0U ? preparedColumn.strataPhasePrimary
                                                             : twoPi * detail::convertBitsToUnitDouble(strataSeed);
        phaseOffsetSecondary = preparedColumn.strataSeed != 0U
                                   ? preparedColumn.strataPhaseSecondary
                                   : twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(strataSeed));
        subBedLookupTable = detail::acquireSubBedLookupTable(strataSeed).data();
    }

    const double normalizedHeight = warpSample.stratigraphicHeightMeters * constants.inverseSubStrataScaleMeters;
    double primaryHarmonicSine = 0.0;
    double secondaryHarmonicSine = 0.0;
    detail::evaluatePairSineHighway(inverseGoldenRatio * normalizedHeight + phaseOffsetPrimary,
                                    squareRootOfTwo * normalizedHeight + phaseOffsetSecondary, primaryHarmonicSine,
                                    secondaryHarmonicSine);
    const double irregularBedCoordinate =
        normalizedHeight + constants.thicknessVariance * (0.58 * primaryHarmonicSine + 0.36 * secondaryHarmonicSine);
    const double bedFloor = std::floor(irregularBedCoordinate);
    const std::int64_t bedIndex = static_cast<std::int64_t>(bedFloor);
    const double bedPhase = std::clamp(irregularBedCoordinate - bedFloor, 0.0, 1.0);

    const detail::SubBedLookupEntry currentBed =
        subBedLookupTable[static_cast<std::size_t>(bedIndex) & detail::subBedLookupIndexMask];
    double smoothedHardnessDelta = static_cast<double>(currentBed.hardnessDelta);
    double smoothedTintDelta = static_cast<double>(currentBed.tintDelta);
    if (bedPhase < beddingBoundaryHalfBand) {
        const detail::SubBedLookupEntry lowerBed =
            subBedLookupTable[static_cast<std::size_t>(bedIndex - 1) & detail::subBedLookupIndexMask];
        const double boundaryWeight = detail::evaluateHermiteSmoothStep(0.0, beddingBoundaryHalfBand, bedPhase);
        smoothedHardnessDelta = std::lerp(0.5 * (static_cast<double>(lowerBed.hardnessDelta) + smoothedHardnessDelta),
                                          smoothedHardnessDelta, boundaryWeight);
        if (computeOptics) {
            smoothedTintDelta = std::lerp(0.5 * (static_cast<double>(lowerBed.tintDelta) + smoothedTintDelta),
                                          smoothedTintDelta, boundaryWeight);
        }
    } else if (bedPhase > 1.0 - beddingBoundaryHalfBand) {
        const detail::SubBedLookupEntry upperBed =
            subBedLookupTable[static_cast<std::size_t>(bedIndex + 1) & detail::subBedLookupIndexMask];
        const double boundaryWeight = detail::evaluateHermiteSmoothStep(1.0 - beddingBoundaryHalfBand, 1.0, bedPhase);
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
        return StratigraphicHorizonSample{
            .layerHardness = static_cast<float>(finalHardness),
            .layerBrittleness = static_cast<float>(finalBrittleness),
            .dominantHorizonIndex = activeHorizon.sourceHorizonIndex,
            .primaryMatterClass = activeHorizon.matterClass,
            .secondaryMatterClass = secondaryMatterClass,
            .secondaryMatterBlend = secondaryMatterBlend,
            .linearAlbedoRgb = baseAlbedoRgb,
            .roughness = baseRoughness,
            .stratigraphicBandPhase = static_cast<float>(bedPhase),
        };
    }

    const double distanceToParting = std::min(bedPhase, 1.0 - bedPhase);
    const float partingDarkening =
        static_cast<float>(1.0 - 0.18 * (1.0 - detail::evaluateHermiteSmoothStep(0.0, 0.06, distanceToParting)));
    const float hardnessLightnessFactor = static_cast<float>(0.90 + 0.22 * finalHardness + 0.08 * smoothedTintDelta);
    const glm::vec3 warmCoolMultiplier{
        1.0f + static_cast<float>(0.08 * smoothedTintDelta),
        1.0f + static_cast<float>(0.02 * smoothedTintDelta),
        1.0f - static_cast<float>(0.06 * smoothedTintDelta),
    };
    const glm::vec3 finalAlbedoRgb =
        glm::clamp(detail::sanitizeLinearAlbedoRgb(baseAlbedoRgb * warmCoolMultiplier *
                                                   (hardnessLightnessFactor * partingDarkening)),
                   glm::vec3{0.02f}, glm::vec3{0.94f});
    const float finalRoughness =
        std::clamp(baseRoughness + static_cast<float>(0.06 * (1.0 - finalHardness)), 0.12f, 0.98f);

    return StratigraphicHorizonSample{
        .layerHardness = static_cast<float>(finalHardness),
        .layerBrittleness = static_cast<float>(finalBrittleness),
        .dominantHorizonIndex = activeHorizon.sourceHorizonIndex,
        .primaryMatterClass = activeHorizon.matterClass,
        .secondaryMatterClass = secondaryMatterClass,
        .secondaryMatterBlend = secondaryMatterBlend,
        .linearAlbedoRgb = finalAlbedoRgb,
        .roughness = finalRoughness,
        .stratigraphicBandPhase = static_cast<float>(bedPhase),
    };
}

[[nodiscard]] inline StratigraphicHorizonSample evaluateStratigraphicHorizons3D(
    const StratigraphicWarpSample& warpSample, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, bool computeOptics = true) noexcept {
    const detail::PreparedGeologicalRecipeConstants constants =
        detail::prepareGeologicalRecipeConstants(recipe, ArchetypeLodContext{});
    return evaluateStratigraphicHorizons3DPrepared(warpSample, preparedColumn, constants, computeOptics);
}

} // namespace derivean::engine::terrainArchetypes
