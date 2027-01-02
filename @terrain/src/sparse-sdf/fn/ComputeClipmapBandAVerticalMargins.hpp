#pragma once

#include "branchless-math/fn/BranchlessSelection.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::terrain::sparseSdf::detail {

struct ClipmapBandAVerticalMargins {
    float upwardMarginMeters = 0.50f;
    float downwardMarginMeters = 0.50f;
};

[[nodiscard]] inline float evaluateClipmapMarginSmoothStepFloat(float lowerEdge, float upperEdge,
                                                                float value) noexcept {
    const float span = upperEdge - lowerEdge;
    if (!(span > 0.0f)) {
        return value >= upperEdge ? 1.0f : 0.0f;
    }
    const float normalized = std::clamp((value - lowerEdge) / span, 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

// Computes provably conservative Band A vertical brick-culling bounds matching the exact GPU Slang VolumeStack signed
// distance clamps (VolumeStackErosion/Fracture/Mantle/Faceted/Prismatic/TerrainContacts + EvaluateSurfaceAnchorSlotSdf)
// so real overhangs/cavities are never clipped while eliminating 2.5x-4x empty air/solid brick inflation.
[[nodiscard]] inline ClipmapBandAVerticalMargins computeClipmapBandAVerticalMargins(
    const engine::terrainArchetypes::PreparedGeologicalColumnStack& stack,
    const engine::terrainArchetypes::GeologicalStackRecipe& recipe, bool hasActiveRecipe, float stackWeight) noexcept {
    if (!hasActiveRecipe || stackWeight <= 1.0e-3f) {
        return ClipmapBandAVerticalMargins{};
    }

    const float slopeMagnitudeScale = std::sqrt(1.0f + stack.localSlopeGradient * stack.localSlopeGradient);
    const float boundedErosionSlopeScale = std::min(slopeMagnitudeScale, 1.55f);
    const float boundedFractureSlopeScale = std::min(slopeMagnitudeScale, 2.0f);
    const float boundedBlockSlopeScale = std::min(slopeMagnitudeScale, 2.5f);
    // Slightly wider slope gates than GPU point-slope ramps conservatively account for 48-point neighborhood smoothing.
    const float cliffWallGate = evaluateClipmapMarginSmoothStepFloat(0.24f, 0.95f, stack.localSlopeGradient);
    const float flatnessGate = 1.0f - evaluateClipmapMarginSmoothStepFloat(0.52f, 1.15f, stack.localSlopeGradient);
    const float talusBandGate = evaluateClipmapMarginSmoothStepFloat(0.12f, 0.44f, stack.localSlopeGradient) *
                                (1.0f - evaluateClipmapMarginSmoothStepFloat(0.55f, 1.25f, stack.localSlopeGradient));

    const float columnarWeight = static_cast<float>(std::clamp(recipe.columnarCoolingJointWeight, 0.0, 1.0));
    const float columnarAttenuation = 1.0f - evaluateClipmapMarginSmoothStepFloat(0.15f, 0.55f, columnarWeight);
    const float clampedColumnarStepMeters =
        std::clamp(static_cast<float>(recipe.columnarStepFractureSpacingMeters), 0.65f, 2.80f);

    // Pass 2 erosion: GPU hard-caps hardLedge <= 0.44 m, softRecess <= 0.56 m, basal alcove <= 0.95 m.
    const float effectiveHardLedgeMeters =
        std::min(static_cast<float>(std::max(0.0, recipe.hardLedgeProtrusionMeters)), 0.44f);
    const float effectiveSoftRecessMeters =
        std::min(static_cast<float>(std::max(0.0, recipe.softLayerRecessDepthMeters)), 0.56f);
    const bool hasBasalAlcove = recipe.basalArchApertureHeightMeters > 0.5 && recipe.basalArchSpanWidthMeters > 0.5 &&
                                recipe.basalArchCellSpacingMeters > 2.0;
    const float basalAlcoveDepthMeters =
        hasBasalAlcove ? std::min(static_cast<float>(recipe.basalArchSpanWidthMeters) * 0.14f, 0.95f) : 0.0f;

    // Pass 3 fractures: GPU hard-caps effectiveAperture <= 0.21 m.
    const float effectiveFractureMeters =
        std::min(static_cast<float>(std::max(0.0, recipe.fractureApertureMeters)), 0.21f);

    // Pass 4a faceted cliff blocks: GPU outward <= 0.41 m, inward <= 0.48 m in normal space.
    const float facetedWeight = static_cast<float>(std::clamp(recipe.facetedPolyhedralBlockWeight, 0.0, 1.0)) *
                                cliffWallGate * (1.0f - 0.85f * columnarWeight);
    const float facetedUpwardMeters = facetedWeight * 0.41f * boundedBlockSlopeScale;
    const float facetedDownwardMeters = facetedWeight * 0.48f * boundedBlockSlopeScale;

    // Pass 4b columnar prisms + Pass 4c gentle-slope embedded megablocks.
    const float columnarUpwardMeters = columnarWeight * std::max(1.80f * talusBandGate, 0.45f);
    const float columnarDownwardMeters = columnarWeight * (0.34f * clampedColumnarStepMeters * 1.85f + 0.36f);
    const float megablockWeight = static_cast<float>(std::clamp(recipe.embeddedMegablockWeight, 0.0, 1.0));
    const float megablockUpwardMeters =
        (megablockWeight > 1.0e-3f)
            ? (megablockWeight *
               std::clamp(static_cast<float>(recipe.embeddedMegablockMaximumRadiusMeters) * 0.78f, 0.85f, 3.40f) *
               flatnessGate * (1.0f - 0.75f * columnarWeight))
            : 0.0f;

    // Pass 3/5 precipitate terrace ledges.
    const float precipitateLipMeters = static_cast<float>(std::max(0.0, recipe.precipitateTerraceLipOverhangMeters));
    const float terraceUpwardMeters =
        precipitateLipMeters > 0.05f ? (std::min(precipitateLipMeters, 1.55f) * 0.35f + 0.30f) : 0.0f;
    const float terraceDownwardMeters =
        precipitateLipMeters > 0.05f ? (std::clamp(precipitateLipMeters * 0.78f, 1.25f, 1.55f) + 0.35f) : 0.0f;

    // Pass 5 mantle uses non-inflating floor (0.0 m upward); only cold glacial crevasses carve downward <= 2.20 m.
    const bool glacialCrevasseActive = recipe.cryosphereIceMantleThicknessMeters > 0.05 &&
                                       stack.localCryosphereIceMask > 0.05f && stack.surfaceTemperatureKelvin < 276.0f;
    const float glacialCrevasseDownwardMeters =
        glacialCrevasseActive
            ? (std::min(static_cast<float>(std::max(0.0, recipe.cryosphereCrevasseApertureMeters)) * 2.4f, 2.20f) *
               stack.localCryosphereIceMask)
            : 0.0f;

    // Pass 6 Paris (2019) SurfaceAnchorSlots: non-additive cavities (<= 2.65 m arch / <= 1.85 m alcove) + talus lobe.
    const float iceColdGate =
        1.0f - evaluateClipmapMarginSmoothStepFloat(268.0f, 278.0f, stack.surfaceTemperatureKelvin);
    const float activeIceMask =
        evaluateClipmapMarginSmoothStepFloat(
            0.05f, 0.55f, static_cast<float>(std::max(0.0, recipe.cryosphereIceMantleThicknessMeters))) *
        iceColdGate;
    const float nonIceGate = 1.0f - evaluateClipmapMarginSmoothStepFloat(0.10f, 0.48f, activeIceMask);
    const float precipitateTerraceAttenuation =
        1.0f - evaluateClipmapMarginSmoothStepFloat(0.15f, 0.35f, precipitateLipMeters);
    const float strataRecipeContrast =
        std::clamp(std::max(static_cast<float>(recipe.hardnessContrastScale) * 0.85f,
                            std::max(static_cast<float>(recipe.softLayerRecessDepthMeters) * 1.35f, 0.0f)),
                   0.0f, 1.0f);
    const float anchorCavityMaximumDepthMeters =
        (strataRecipeContrast > 0.24f) ? 2.65f : ((strataRecipeContrast > 0.16f) ? 1.85f : 0.0f);
    const float anchorCavityDownwardMeters = anchorCavityMaximumDepthMeters * cliffWallGate * columnarAttenuation *
                                             nonIceGate * precipitateTerraceAttenuation * boundedErosionSlopeScale;
    const float talusSlotUpwardMeters =
        0.42f * talusBandGate *
        evaluateClipmapMarginSmoothStepFloat(0.05f, 0.45f,
                                             static_cast<float>(std::max(0.0, recipe.talusDepositThicknessMeters))) *
        columnarAttenuation * nonIceGate;

    const float cliffProtrusionMeters = effectiveHardLedgeMeters * cliffWallGate * boundedErosionSlopeScale +
                                        columnarUpwardMeters + facetedUpwardMeters + terraceUpwardMeters +
                                        talusSlotUpwardMeters;
    const float upwardReachMeters = std::max(cliffProtrusionMeters, megablockUpwardMeters);
    const float downwardReachMeters =
        (effectiveSoftRecessMeters + basalAlcoveDepthMeters) * cliffWallGate * boundedErosionSlopeScale +
        effectiveFractureMeters * cliffWallGate * boundedFractureSlopeScale + columnarDownwardMeters +
        facetedDownwardMeters + terraceDownwardMeters + glacialCrevasseDownwardMeters + anchorCavityDownwardMeters;

    constexpr float conservativeBandASafetyPadMeters = 0.45f;
    return ClipmapBandAVerticalMargins{
        .upwardMarginMeters = engine::branchlessMath::clampBranchlessFloat(
            upwardReachMeters + conservativeBandASafetyPadMeters, 0.50f, 8.0f),
        .downwardMarginMeters = engine::branchlessMath::clampBranchlessFloat(
            downwardReachMeters + conservativeBandASafetyPadMeters, 0.50f, 10.0f),
    };
}

} // namespace derivean::terrain::sparseSdf::detail
