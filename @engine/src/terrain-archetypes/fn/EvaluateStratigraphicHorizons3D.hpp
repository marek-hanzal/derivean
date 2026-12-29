#pragma once

#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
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

struct UnevenSubBedProperty {
    double hardnessDelta = 0.0;
    double tintDelta = 0.0;
};

[[nodiscard]] inline UnevenSubBedProperty sampleUnevenSubBedProperty(std::int64_t bedIndex,
                                                                     std::uint64_t columnSeed) noexcept {
    const std::uint64_t baseHash =
        mixSplitMix64Bits(static_cast<std::uint64_t>(bedIndex) * 0x9E3779B97F4A7C15ULL ^ columnSeed);
    const std::uint64_t tintHash = mixSplitMix64Bits(baseHash ^ 0x517CC1B727220A95ULL);
    const double signedUniform = 2.0 * convertBitsToUnitDouble(baseHash) - 1.0;
    // Skew slightly toward bimodal resistant-vs-recessed beds while remaining strictly monotonic in [-1, 1].
    const double absoluteUniform = std::abs(signedUniform);
    const double bimodalHardnessDelta =
        std::copysign(std::lerp(std::sqrt(absoluteUniform), absoluteUniform, 0.30), signedUniform);
    const double signedTint = 2.0 * convertBitsToUnitDouble(tintHash) - 1.0;
    return UnevenSubBedProperty{
        .hardnessDelta = bimodalHardnessDelta,
        .tintDelta = signedTint,
    };
}

} // namespace detail

// Pass 2: Maps warped 3D stratigraphic height into authoritative PreparedGeologicalColumnStack horizons plus
// strictly monotonic, uneven physical sub-bedding laminations (variable bed thickness, C1 smooth across partings).
[[nodiscard]] inline StratigraphicHorizonSample evaluateStratigraphicHorizons3D(
    const StratigraphicWarpSample& warpSample, const PreparedGeologicalColumnStack& preparedColumn,
    const GeologicalStackRecipe& recipe, bool computeOptics = true) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double inverseGoldenRatio = 0.6180339887498949;
    constexpr double squareRootOfTwo = 1.4142135623730951;
    constexpr double beddingBoundaryHalfBand = 0.08;

    const std::size_t horizonCount =
        std::min(static_cast<std::size_t>(preparedColumn.horizonCount), maximumPreparedGeologicalHorizons);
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
        preparedColumn.baseMacroElevationMeters +
        detail::sanitizeFiniteDouble(recipe.stratigraphicReferenceTopOffsetMeters, 0.0);
    const double stratigraphicDepthMeters = stratigraphicReferenceDatumMeters - warpSample.stratigraphicHeightMeters;
    const double clampedLookupDepthMeters = std::max(0.0, stratigraphicDepthMeters);

    std::size_t activeSlotIndex = horizonCount - 1U;
    for (std::size_t slotIndex = 0U; slotIndex < horizonCount; ++slotIndex) {
        const auto& candidateHorizon = preparedColumn.horizons[slotIndex];
        const double horizonBottomDepthMeters =
            candidateHorizon.horizonTopDepthMeters + candidateHorizon.thicknessMeters;
        if (clampedLookupDepthMeters < horizonBottomDepthMeters || slotIndex + 1U == horizonCount) {
            activeSlotIndex = slotIndex;
            break;
        }
    }

    const PreparedGeologicalHorizon& activeHorizon = preparedColumn.horizons[activeSlotIndex];
    std::uint8_t secondaryMatterClass = activeHorizon.matterClass;
    float secondaryMatterBlend = 0.0f;
    double baseHardness = static_cast<double>(activeHorizon.hardness);
    double baseBrittleness = static_cast<double>(activeHorizon.brittleness);
    glm::vec3 baseAlbedoRgb = activeHorizon.linearAlbedoRgb;
    float baseRoughness = activeHorizon.roughness;

    // Smooth contact transition between neighboring authoritative horizons (sharpened by unconformity sharpness).
    const double localDepthInHorizonMeters =
        std::max(0.0, clampedLookupDepthMeters - activeHorizon.horizonTopDepthMeters);
    const double remainingToBottomMeters =
        std::max(0.0, (activeHorizon.horizonTopDepthMeters + activeHorizon.thicknessMeters) - clampedLookupDepthMeters);
    const double contactTransitionWidthMeters =
        std::clamp(0.45 * (1.0 - 0.85 * static_cast<double>(activeHorizon.basalUnconformitySharpness)), 0.04, 0.45);
    if (activeSlotIndex + 1U < horizonCount && remainingToBottomMeters < contactTransitionWidthMeters) {
        const PreparedGeologicalHorizon& lowerHorizon = preparedColumn.horizons[activeSlotIndex + 1U];
        const double blendToLower =
            0.5 * (1.0 - detail::evaluateHermiteSmoothStep(0.0, contactTransitionWidthMeters, remainingToBottomMeters));
        secondaryMatterClass = lowerHorizon.matterClass;
        secondaryMatterBlend = static_cast<float>(blendToLower);
        baseHardness = std::lerp(baseHardness, static_cast<double>(lowerHorizon.hardness), blendToLower);
        baseBrittleness = std::lerp(baseBrittleness, static_cast<double>(lowerHorizon.brittleness), blendToLower);
        baseAlbedoRgb = glm::mix(baseAlbedoRgb, lowerHorizon.linearAlbedoRgb, static_cast<float>(blendToLower));
        baseRoughness = std::lerp(baseRoughness, lowerHorizon.roughness, static_cast<float>(blendToLower));
    } else if (activeSlotIndex > 0U && localDepthInHorizonMeters < contactTransitionWidthMeters) {
        const PreparedGeologicalHorizon& upperHorizon = preparedColumn.horizons[activeSlotIndex - 1U];
        const double blendToUpper = 0.5 * (1.0 - detail::evaluateHermiteSmoothStep(0.0, contactTransitionWidthMeters,
                                                                                   localDepthInHorizonMeters));
        secondaryMatterClass = upperHorizon.matterClass;
        secondaryMatterBlend = static_cast<float>(blendToUpper);
        baseHardness = std::lerp(baseHardness, static_cast<double>(upperHorizon.hardness), blendToUpper);
        baseBrittleness = std::lerp(baseBrittleness, static_cast<double>(upperHorizon.brittleness), blendToUpper);
        baseAlbedoRgb = glm::mix(baseAlbedoRgb, upperHorizon.linearAlbedoRgb, static_cast<float>(blendToUpper));
        baseRoughness = std::lerp(baseRoughness, upperHorizon.roughness, static_cast<float>(blendToUpper));
    }

    // Strictly monotonic irregular sub-strata coordinate warp (incommensurate harmonics -> 4:1 variable bed thickness).
    const double subStrataScaleMeters = std::max(detail::sanitizeNonNegativeDouble(recipe.subStrataScaleMeters), 0.25);
    const double thicknessVariance =
        std::clamp(detail::sanitizeFiniteDouble(recipe.subStrataThicknessVariance, 0.45), 0.0, 0.85);
    const std::uint64_t strataSeed = detail::mixSplitMix64Bits(preparedColumn.planetSeed ^ 0x53545241544132ULL);
    const double phaseOffsetPrimary = twoPi * detail::convertBitsToUnitDouble(strataSeed);
    const double phaseOffsetSecondary = twoPi * detail::convertBitsToUnitDouble(detail::mixSplitMix64Bits(strataSeed));

    const double normalizedHeight = warpSample.stratigraphicHeightMeters / subStrataScaleMeters;
    const double irregularBedCoordinate =
        normalizedHeight +
        thicknessVariance * (0.58 * std::sin(inverseGoldenRatio * normalizedHeight + phaseOffsetPrimary) +
                             0.36 * std::sin(squareRootOfTwo * normalizedHeight + phaseOffsetSecondary));
    const double bedFloor = std::floor(irregularBedCoordinate);
    const std::int64_t bedIndex = static_cast<std::int64_t>(bedFloor);
    const double bedPhase = std::clamp(irregularBedCoordinate - bedFloor, 0.0, 1.0);

    const detail::UnevenSubBedProperty currentBed = detail::sampleUnevenSubBedProperty(bedIndex, strataSeed);
    double smoothedHardnessDelta = currentBed.hardnessDelta;
    double smoothedTintDelta = currentBed.tintDelta;
    if (bedPhase < beddingBoundaryHalfBand) {
        const detail::UnevenSubBedProperty lowerBed = detail::sampleUnevenSubBedProperty(bedIndex - 1, strataSeed);
        const double boundaryWeight = detail::evaluateHermiteSmoothStep(0.0, beddingBoundaryHalfBand, bedPhase);
        smoothedHardnessDelta = std::lerp(0.5 * (lowerBed.hardnessDelta + currentBed.hardnessDelta),
                                          currentBed.hardnessDelta, boundaryWeight);
        smoothedTintDelta =
            std::lerp(0.5 * (lowerBed.tintDelta + currentBed.tintDelta), currentBed.tintDelta, boundaryWeight);
    } else if (bedPhase > 1.0 - beddingBoundaryHalfBand) {
        const detail::UnevenSubBedProperty upperBed = detail::sampleUnevenSubBedProperty(bedIndex + 1, strataSeed);
        const double boundaryWeight = detail::evaluateHermiteSmoothStep(1.0 - beddingBoundaryHalfBand, 1.0, bedPhase);
        smoothedHardnessDelta = std::lerp(currentBed.hardnessDelta,
                                          0.5 * (currentBed.hardnessDelta + upperBed.hardnessDelta), boundaryWeight);
        smoothedTintDelta =
            std::lerp(currentBed.tintDelta, 0.5 * (currentBed.tintDelta + upperBed.tintDelta), boundaryWeight);
    }

    const double hardnessContrast =
        std::clamp(detail::sanitizeFiniteDouble(recipe.hardnessContrastScale, 1.0), 0.10, 2.50);
    const double brittlenessContrast =
        std::clamp(detail::sanitizeFiniteDouble(recipe.brittlenessContrastScale, 1.0), 0.10, 2.50);

    // Extreme authoritative horizons preserve their competence identity while intermediate beds stratify strongly.
    const double centerAffinity = 1.0 - std::min(1.0, 2.0 * std::abs(baseHardness - 0.5));
    const double subBedHardnessAmplitude = (0.12 + 0.22 * centerAffinity) * hardnessContrast;
    const double contrastedBaseHardness = 0.5 + (baseHardness - 0.5) * hardnessContrast;
    const double finalHardness =
        std::clamp(contrastedBaseHardness + subBedHardnessAmplitude * smoothedHardnessDelta, 0.02, 0.98);

    const double brittlenessCenterAffinity = 1.0 - std::min(1.0, 2.0 * std::abs(baseBrittleness - 0.5));
    const double subBedBrittlenessAmplitude = (0.08 + 0.18 * brittlenessCenterAffinity) * brittlenessContrast;
    const double contrastedBaseBrittleness = 0.5 + (baseBrittleness - 0.5) * brittlenessContrast;
    const double finalBrittleness =
        std::clamp(contrastedBaseBrittleness + subBedBrittlenessAmplitude * smoothedHardnessDelta, 0.0, 1.0);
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

    // Subtle mineralogical sub-bed shading and bedding-plane parting darkening within physical USGS gamut.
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

} // namespace derivean::engine::terrainArchetypes
