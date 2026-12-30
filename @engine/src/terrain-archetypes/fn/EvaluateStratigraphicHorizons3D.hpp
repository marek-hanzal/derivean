#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalStratigraphicSubBedEvaluation.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "terrain-archetypes/schema/StratigraphicWarpSample.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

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

    const detail::IrregularSubBedModulationSample subBed = detail::evaluateIrregularSubBedModulation(
        warpSample.stratigraphicHeightMeters, baseHardness, baseBrittleness, baseAlbedoRgb, baseRoughness,
        preparedColumn, constants, computeOptics, columnInvariants);

    return StratigraphicHorizonSample{
        .layerHardness = subBed.finalHardness,
        .layerBrittleness = subBed.finalBrittleness,
        .dominantHorizonIndex = activeHorizon.sourceHorizonIndex,
        .primaryMatterClass = activeHorizon.matterClass,
        .secondaryMatterClass = secondaryMatterClass,
        .secondaryMatterBlend = secondaryMatterBlend,
        .linearAlbedoRgb = subBed.finalAlbedoRgb,
        .roughness = subBed.finalRoughness,
        .stratigraphicBandPhase = subBed.stratigraphicBandPhase,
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
