// VolumeStack Pass 2: conserved 16-horizon ColumnStratigraphyState lookup with C^1 unconformity-gated contact
// blending, cached center-horizon bracket reuse across Band A tetrahedron normal taps, and 5-bit fallback classes.
#pragma once

#include "sparse-sdf/VolumeStackHorizonHelpers.slang"

StratigraphicHorizonSample evaluateStratigraphicHorizonsAndBracket3D(
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float stratigraphicDepthMeters, float filterWidthMeters, bool evaluateOptics,
    out StratigraphicHorizonBracket bracketOut) {
    bracketOut = makeEmptyStratigraphicHorizonBracket();
    StratigraphicHorizonSample result;
    result.hardness = 0.55;
    result.brittleness = 0.50;
    result.linearAlbedoRgb = columnContext.fallbackOptics.xyz;
    result.roughness = columnContext.fallbackOptics.w;
    result.primaryMatterClass = unpackColumnFallbackMatterClass(columnContext.packedMetadata);
    result.secondaryMatterClass = result.primaryMatterClass;
    result.secondaryMatterBlend = 0.0;
    result.stratigraphicBandPhase = 0.5;
    result.partingSeamIntensity = 0.0;

    const uint horizonCount =
        min(loadStratigraphyHorizonCount(stratigraphyRecords, stratigraphyIndex), sparseSdfMaximumHorizons);
    if (horizonCount == 0u) {
        return result;
    }

    const float clampedDepthMeters = max(stratigraphicDepthMeters, 0.0);
    uint activeIndex = horizonCount - 1u;
    [loop]
    for (uint index = 0u; index < horizonCount; ++index) {
        const float2 depthAndThickness =
            loadStratigraphyHorizonDepthAndThickness(stratigraphyRecords, stratigraphyIndex, index);
        const float topDepth = depthAndThickness.x;
        const float thickness = max(depthAndThickness.y, 0.05);
        if (clampedDepthMeters < topDepth + thickness) {
            activeIndex = index;
            break;
        }
    }

    const GpuGeologicalHorizon activeHorizon =
        loadStratigraphyHorizon(stratigraphyRecords, stratigraphyIndex, activeIndex);
    float activeRoughness = 0.80;
    float activeUnconformity = 0.35;
    uint activeMatterClass = 0u;
    unpackHorizonMetadata(activeHorizon.packedMetadata, activeRoughness, activeUnconformity, activeMatterClass);

    float hardness = activeHorizon.depthThicknessHardnessBrittleness.z;
    float brittleness = activeHorizon.depthThicknessHardnessBrittleness.w;
    float3 albedoRgb =
        float3(activeHorizon.linearAlbedoRed, activeHorizon.linearAlbedoGreen, activeHorizon.linearAlbedoBlue);
    float roughness = activeRoughness;
    uint secondaryMatterClass = activeMatterClass;
    float secondaryBlend = 0.0;

    const float activeTop = activeHorizon.depthThicknessHardnessBrittleness.x;
    const float activeThickness = max(activeHorizon.depthThicknessHardnessBrittleness.y, 0.10);
    const float contactWidth =
        min(max(lerp(2.40, 1.35, activeUnconformity), filterWidthMeters * 0.65), activeThickness * 0.49);

    bracketOut.valid = true;
    bracketOut.activeTopMeters = activeTop;
    bracketOut.activeBottomMeters = activeTop + activeThickness;
    bracketOut.activeHardness = hardness;
    bracketOut.activeBrittleness = brittleness;
    bracketOut.contactWidthMeters = contactWidth;

    const float neighborFetchReachMeters = contactWidth + 1.25;
    if (activeIndex > 0u && clampedDepthMeters - activeTop < neighborFetchReachMeters) {
        const GpuGeologicalHorizon upperHorizon =
            loadStratigraphyHorizon(stratigraphyRecords, stratigraphyIndex, activeIndex - 1u);
        bracketOut.hasUpperNeighbor = true;
        bracketOut.upperHardness = upperHorizon.depthThicknessHardnessBrittleness.z;
        bracketOut.upperBrittleness = upperHorizon.depthThicknessHardnessBrittleness.w;
        if (clampedDepthMeters - activeTop < contactWidth) {
            const float blendWeight =
                0.5 * (1.0 - smoothstep(0.0, max(contactWidth, 0.02), clampedDepthMeters - activeTop));
            hardness = lerp(hardness, bracketOut.upperHardness, blendWeight);
            brittleness = lerp(brittleness, bracketOut.upperBrittleness, blendWeight);
            if (evaluateOptics) {
                float upperRoughness = 0.80;
                float unusedUpperUnconformity = 0.35;
                uint upperMatterClass = activeMatterClass;
                unpackHorizonMetadata(upperHorizon.packedMetadata, upperRoughness, unusedUpperUnconformity,
                                      upperMatterClass);
                albedoRgb = lerp(
                    albedoRgb,
                    float3(upperHorizon.linearAlbedoRed, upperHorizon.linearAlbedoGreen, upperHorizon.linearAlbedoBlue),
                    blendWeight);
                roughness = lerp(roughness, upperRoughness, blendWeight);
                secondaryMatterClass = upperMatterClass;
                secondaryBlend = blendWeight;
            }
        }
    }
    if (activeIndex + 1u < horizonCount && (activeTop + activeThickness) - clampedDepthMeters < neighborFetchReachMeters) {
        const GpuGeologicalHorizon lowerHorizon =
            loadStratigraphyHorizon(stratigraphyRecords, stratigraphyIndex, activeIndex + 1u);
        bracketOut.hasLowerNeighbor = true;
        bracketOut.lowerHardness = lowerHorizon.depthThicknessHardnessBrittleness.z;
        bracketOut.lowerBrittleness = lowerHorizon.depthThicknessHardnessBrittleness.w;
        const float distanceToBottomMeters = (activeTop + activeThickness) - clampedDepthMeters;
        if (distanceToBottomMeters < contactWidth && !(activeIndex > 0u && clampedDepthMeters - activeTop < contactWidth)) {
            const float blendWeight = 0.5 * (1.0 - smoothstep(0.0, max(contactWidth, 0.02), distanceToBottomMeters));
            hardness = lerp(hardness, bracketOut.lowerHardness, blendWeight);
            brittleness = lerp(brittleness, bracketOut.lowerBrittleness, blendWeight);
            if (evaluateOptics) {
                float lowerRoughness = 0.80;
                float unusedLowerUnconformity = 0.35;
                uint lowerMatterClass = activeMatterClass;
                unpackHorizonMetadata(lowerHorizon.packedMetadata, lowerRoughness, unusedLowerUnconformity,
                                      lowerMatterClass);
                albedoRgb = lerp(
                    albedoRgb,
                    float3(lowerHorizon.linearAlbedoRed, lowerHorizon.linearAlbedoGreen, lowerHorizon.linearAlbedoBlue),
                    blendWeight);
                roughness = lerp(roughness, lowerRoughness, blendWeight);
                secondaryMatterClass = lowerMatterClass;
                secondaryBlend = blendWeight;
            }
        }
    }

    float subResistance = 0.0;
    float bandPhase = 0.5;
    float partingSeam = 0.0;
    evaluateUnevenSubBedProfile(
        clampedDepthMeters, recipe.pass2Horizons.w, saturate(recipe.pass2And3Carving.x),
        columnContext.strataPhasePrimary, evaluateOptics, subResistance, bandPhase, partingSeam);

    const float subStrataNyquist =
        1.0 - smoothstep(0.24, 0.58, filterWidthMeters / max(recipe.pass2Horizons.w, 0.35));
    const float hardnessContrast = max(recipe.pass2Horizons.z, 0.0) * subStrataNyquist;
    const float brittlenessContrast = max(recipe.pass2And3Carving.y, 0.0) * subStrataNyquist;
    result.hardness = saturate(hardness + subResistance * 0.24 * hardnessContrast);
    result.brittleness = saturate(brittleness + subResistance * 0.20 * brittlenessContrast);
    if (evaluateOptics) {
        const float bedLuminanceModulation = lerp(1.0, lerp(0.95, 1.05, bandPhase), subStrataNyquist);
        result.linearAlbedoRgb = clamp(albedoRgb * bedLuminanceModulation, float3(0.008), float3(0.95));
        result.roughness = saturate(roughness);
        result.primaryMatterClass = activeMatterClass;
        result.secondaryMatterClass = secondaryMatterClass;
        result.secondaryMatterBlend = saturate(secondaryBlend);
        result.stratigraphicBandPhase = bandPhase;
        result.partingSeamIntensity = 0.0;
    }
    return result;
}

StratigraphicHorizonSample evaluateStratigraphicHorizons3D(VolumeStackStratigraphyBuffer stratigraphyRecords,
                                                           uint stratigraphyIndex, GpuColumnContextCell columnContext,
                                                           GpuGeologicalStackRecipe recipe,
                                                           float stratigraphicDepthMeters,
                                                           float filterWidthMeters = 0.05,
                                                           bool evaluateOptics = true) {
    StratigraphicHorizonBracket unusedBracket;
    return evaluateStratigraphicHorizonsAndBracket3D(stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
                                                     stratigraphicDepthMeters, filterWidthMeters, evaluateOptics,
                                                     unusedBracket);
}

StratigraphicHorizonSample evaluateStratigraphicHorizonFromBracket3D(
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, GpuColumnContextCell columnContext,
    GpuGeologicalStackRecipe recipe, float stratigraphicDepthMeters, float filterWidthMeters,
    StratigraphicHorizonBracket centerBracket) {
    const float clampedDepthMeters = max(stratigraphicDepthMeters, 0.0);
    if (!centerBracket.valid || clampedDepthMeters < centerBracket.activeTopMeters ||
        clampedDepthMeters >= centerBracket.activeBottomMeters) {
        return evaluateStratigraphicHorizons3D(stratigraphyRecords, stratigraphyIndex, columnContext, recipe,
                                               stratigraphicDepthMeters, filterWidthMeters, false);
    }

    float hardness = centerBracket.activeHardness;
    float brittleness = centerBracket.activeBrittleness;
    if (centerBracket.hasUpperNeighbor &&
        clampedDepthMeters - centerBracket.activeTopMeters < centerBracket.contactWidthMeters) {
        const float blendWeight =
            0.5 * (1.0 - smoothstep(0.0, max(centerBracket.contactWidthMeters, 0.02),
                                    clampedDepthMeters - centerBracket.activeTopMeters));
        hardness = lerp(hardness, centerBracket.upperHardness, blendWeight);
        brittleness = lerp(brittleness, centerBracket.upperBrittleness, blendWeight);
    } else if (centerBracket.hasLowerNeighbor &&
               centerBracket.activeBottomMeters - clampedDepthMeters < centerBracket.contactWidthMeters) {
        const float blendWeight =
            0.5 * (1.0 - smoothstep(0.0, max(centerBracket.contactWidthMeters, 0.02),
                                    centerBracket.activeBottomMeters - clampedDepthMeters));
        hardness = lerp(hardness, centerBracket.lowerHardness, blendWeight);
        brittleness = lerp(brittleness, centerBracket.lowerBrittleness, blendWeight);
    }

    float subResistance = 0.0;
    float unusedBandPhase = 0.5;
    float unusedPartingSeam = 0.0;
    evaluateUnevenSubBedProfile(clampedDepthMeters, recipe.pass2Horizons.w, saturate(recipe.pass2And3Carving.x),
                                columnContext.strataPhasePrimary, false, subResistance, unusedBandPhase,
                                unusedPartingSeam);
    const float subStrataNyquist =
        1.0 - smoothstep(0.24, 0.58, filterWidthMeters / max(recipe.pass2Horizons.w, 0.35));
    const float hardnessContrast = max(recipe.pass2Horizons.z, 0.0) * subStrataNyquist;
    const float brittlenessContrast = max(recipe.pass2And3Carving.y, 0.0) * subStrataNyquist;

    StratigraphicHorizonSample result;
    result.hardness = saturate(hardness + subResistance * 0.24 * hardnessContrast);
    result.brittleness = saturate(brittleness + subResistance * 0.20 * brittlenessContrast);
    result.linearAlbedoRgb = float3(0.0, 0.0, 0.0);
    result.roughness = 0.80;
    result.primaryMatterClass = 0u;
    result.secondaryMatterClass = 0u;
    result.secondaryMatterBlend = 0.0;
    result.stratigraphicBandPhase = 0.5;
    result.partingSeamIntensity = 0.0;
    return result;
}
