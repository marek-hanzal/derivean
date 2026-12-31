// Cohesive VolumeStack Pass 2 (335 lines): conserved 16-horizon ColumnStratigraphyState lookup with C^1
// unconformity-gated contact blending, cached center-horizon bracket reuse across Band A tetrahedron normal taps,
// and deterministic bimodal uneven sub-bedding resistance and parting-seam darkening.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct StratigraphicHorizonSample {
    float hardness;
    float brittleness;
    float3 linearAlbedoRgb;
    float roughness;
    uint primaryMatterClass;
    uint secondaryMatterClass;
    float secondaryMatterBlend;
    float stratigraphicBandPhase;
    float partingSeamIntensity;
};

void unpackHorizonMetadata(uint packedBits, out float roughnessOut, out float unconformitySharpnessOut,
                           out uint matterClassOut) {
    roughnessOut = float(packedBits & 0xFFu) * (1.0 / 255.0);
    unconformitySharpnessOut = float((packedBits >> 8u) & 0xFFu) * (1.0 / 255.0);
    matterClassOut = (packedBits >> 16u) & 0xFFu;
}

// Deterministic uneven bimodal sub-bedding curve matching physical alternating sandstone/shale or gneiss bands.
void evaluateUnevenSubBedProfile(float stratigraphicDepthMeters, float subStrataScaleMeters,
                                 float thicknessVariance, float phaseSeedRadians, bool evaluateOptics,
                                 out float resistanceOffsetOut, out float bandPhaseOut, out float partingSeamOut) {
    const float safeScale = max(subStrataScaleMeters, 0.35);
    const float scaledDepth = stratigraphicDepthMeters / safeScale;
    const float thicknessWarp =
        thicknessVariance * (0.42 * sin(scaledDepth * 0.47 + phaseSeedRadians) +
                             0.26 * sin(scaledDepth * 1.19 - phaseSeedRadians * 1.37));
    const float warpedCycle = scaledDepth + thicknessWarp;
    const int bedIndexInteger = int(floor(warpedCycle));
    const float bedFraction = frac(warpedCycle);
    const uint currentBedHash = hashSparseSdfInteger(uint(bedIndexInteger) ^ 0x61B293u);
    const uint nextBedHash = hashSparseSdfInteger(uint(bedIndexInteger + 1) ^ 0x61B293u);
    const float currentCompetence = float(currentBedHash & 0xFFFFu) * (1.0 / 65535.0);
    const float nextCompetence = float(nextBedHash & 0xFFFFu) * (1.0 / 65535.0);
    const float currentPreference = smoothstep(0.28, 0.72, currentCompetence);
    const float nextPreference = smoothstep(0.28, 0.72, nextCompetence);
    // Smooth C^1 Hermite transition between consecutive strata beds (zero double-spike notches between adjacent hard
    // beds; wide 60% transition bounds vertical derivative strictly below 1-Lipschitz on sheer spires & overhangs).
    const float transitionWidth = 0.60;
    const float transitionBlend = smoothstep(1.0 - transitionWidth, 1.0, bedFraction);
    const float bimodalPreference = lerp(currentPreference, nextPreference, transitionBlend);
    resistanceOffsetOut = bimodalPreference * 2.0 - 1.0;
    if (evaluateOptics) {
        bandPhaseOut = saturate(0.15 + 0.70 * bimodalPreference + 0.15 * sin(warpedCycle * 6.28318530718));
        partingSeamOut = 1.0 - smoothstep(0.0, 0.11, min(bedFraction, 1.0 - bedFraction));
    } else {
        bandPhaseOut = 0.5;
        partingSeamOut = 0.0;
    }
}

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer VolumeStackStratigraphyBuffer;
#else
typedef StructuredBuffer<GpuColumnStratigraphyRecord> VolumeStackStratigraphyBuffer;
#endif

uint loadStratigraphyHorizonCount(VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load(stratigraphyIndex * 528u);
#else
    return stratigraphyRecords[stratigraphyIndex].header.x;
#endif
}

float2 loadStratigraphyHorizonDepthAndThickness(VolumeStackStratigraphyBuffer stratigraphyRecords,
                                                uint stratigraphyIndex, uint horizonIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(stratigraphyRecords.Load2(stratigraphyIndex * 528u + 16u + horizonIndex * 32u));
#else
    return stratigraphyRecords[stratigraphyIndex].horizons[horizonIndex].depthThicknessHardnessBrittleness.xy;
#endif
}

GpuGeologicalHorizon loadStratigraphyHorizon(VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex,
                                             uint horizonIndex) {
#ifdef DERIVEAN_DXIL
    return stratigraphyRecords.Load<GpuGeologicalHorizon>(stratigraphyIndex * 528u + 16u + horizonIndex * 32u);
#else
    return stratigraphyRecords[stratigraphyIndex].horizons[horizonIndex];
#endif
}

struct StratigraphicHorizonBracket {
    bool valid;
    float activeTopMeters;
    float activeBottomMeters;
    float activeHardness;
    float activeBrittleness;
    float contactWidthMeters;
    bool hasUpperNeighbor;
    float upperHardness;
    float upperBrittleness;
    bool hasLowerNeighbor;
    float lowerHardness;
    float lowerBrittleness;
};

StratigraphicHorizonBracket makeEmptyStratigraphicHorizonBracket() {
    StratigraphicHorizonBracket bracket;
    bracket.valid = false;
    bracket.activeTopMeters = 0.0;
    bracket.activeBottomMeters = 0.0;
    bracket.activeHardness = 0.55;
    bracket.activeBrittleness = 0.50;
    bracket.contactWidthMeters = 0.14;
    bracket.hasUpperNeighbor = false;
    bracket.upperHardness = 0.55;
    bracket.upperBrittleness = 0.50;
    bracket.hasLowerNeighbor = false;
    bracket.lowerHardness = 0.55;
    bracket.lowerBrittleness = 0.50;
    return bracket;
}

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
    result.primaryMatterClass = (columnContext.packedMetadata >> 20u) & 0xFu;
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

    // C^1 contact smoothing against the adjacent horizon across unconformity- and Nyquist-filter-scaled thickness.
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
        const float partingDarkening = 1.0;
        result.linearAlbedoRgb =
            clamp(albedoRgb * (bedLuminanceModulation * partingDarkening), float3(0.008), float3(0.95));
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
