// VolumeStack Pass 2: Conserved 16-horizon ColumnStratigraphyState lookup with C^1 unconformity-gated contact
// blending and deterministic bimodal uneven sub-bedding resistance and parting-seam darkening.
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
                                 float thicknessVariance, float phaseSeedRadians, out float resistanceOffsetOut,
                                 out float bandPhaseOut, out float partingSeamOut) {
    const float safeScale = max(subStrataScaleMeters, 0.35);
    const float scaledDepth = stratigraphicDepthMeters / safeScale;
    const float thicknessWarp =
        thicknessVariance * (0.42 * sin(scaledDepth * 0.47 + phaseSeedRadians) +
                             0.26 * sin(scaledDepth * 1.19 - phaseSeedRadians * 1.37));
    const float warpedCycle = scaledDepth + thicknessWarp;
    const float bedIndex = floor(warpedCycle);
    const float bedFraction = frac(warpedCycle);
    const uint bedHash = hashSparseSdfInteger(uint(int(bedIndex)) ^ 0x61B293u);
    const float bedCompetence = float(bedHash & 0xFFFFu) * (1.0 / 65535.0);
    const float bimodalPreference = smoothstep(0.28, 0.72, bedCompetence);
    const float edgeSoftness = 0.09;
    const float bedPlateau = smoothstep(0.0, edgeSoftness, bedFraction) *
                             (1.0 - smoothstep(1.0 - edgeSoftness, 1.0, bedFraction));
    const float partingProximity = 1.0 - smoothstep(0.0, 0.11, min(bedFraction, 1.0 - bedFraction));
    resistanceOffsetOut = (bimodalPreference * 2.0 - 1.0) * bedPlateau;
    bandPhaseOut = saturate(0.15 + 0.70 * bimodalPreference + 0.15 * sin(warpedCycle * 6.28318530718));
    partingSeamOut = partingProximity;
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

StratigraphicHorizonSample evaluateStratigraphicHorizons3D(VolumeStackStratigraphyBuffer stratigraphyRecords,
                                                           uint stratigraphyIndex, GpuColumnContextCell columnContext,
                                                           GpuGeologicalStackRecipe recipe,
                                                           float stratigraphicDepthMeters,
                                                           float filterWidthMeters = 0.05) {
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
        min(max(lerp(0.55, 0.14, activeUnconformity), filterWidthMeters * 0.65), activeThickness * 0.49);
    if (activeIndex > 0u && clampedDepthMeters - activeTop < contactWidth) {
        const GpuGeologicalHorizon upperHorizon =
            loadStratigraphyHorizon(stratigraphyRecords, stratigraphyIndex, activeIndex - 1u);
        float upperRoughness = 0.80;
        float unusedUpperUnconformity = 0.35;
        uint upperMatterClass = activeMatterClass;
        unpackHorizonMetadata(upperHorizon.packedMetadata, upperRoughness, unusedUpperUnconformity, upperMatterClass);
        const float blendWeight = 0.5 * (1.0 - smoothstep(0.0, max(contactWidth, 0.02), clampedDepthMeters - activeTop));
        hardness = lerp(hardness, upperHorizon.depthThicknessHardnessBrittleness.z, blendWeight);
        brittleness = lerp(brittleness, upperHorizon.depthThicknessHardnessBrittleness.w, blendWeight);
        albedoRgb = lerp(
            albedoRgb, float3(upperHorizon.linearAlbedoRed, upperHorizon.linearAlbedoGreen, upperHorizon.linearAlbedoBlue),
            blendWeight);
        roughness = lerp(roughness, upperRoughness, blendWeight);
        secondaryMatterClass = upperMatterClass;
        secondaryBlend = blendWeight;
    } else if (activeIndex + 1u < horizonCount && (activeTop + activeThickness) - clampedDepthMeters < contactWidth) {
        const GpuGeologicalHorizon lowerHorizon =
            loadStratigraphyHorizon(stratigraphyRecords, stratigraphyIndex, activeIndex + 1u);
        float lowerRoughness = 0.80;
        float unusedLowerUnconformity = 0.35;
        uint lowerMatterClass = activeMatterClass;
        unpackHorizonMetadata(lowerHorizon.packedMetadata, lowerRoughness, unusedLowerUnconformity, lowerMatterClass);
        const float distanceToBottomMeters = (activeTop + activeThickness) - clampedDepthMeters;
        const float blendWeight = 0.5 * (1.0 - smoothstep(0.0, max(contactWidth, 0.02), distanceToBottomMeters));
        hardness = lerp(hardness, lowerHorizon.depthThicknessHardnessBrittleness.z, blendWeight);
        brittleness = lerp(brittleness, lowerHorizon.depthThicknessHardnessBrittleness.w, blendWeight);
        albedoRgb = lerp(
            albedoRgb, float3(lowerHorizon.linearAlbedoRed, lowerHorizon.linearAlbedoGreen, lowerHorizon.linearAlbedoBlue),
            blendWeight);
        roughness = lerp(roughness, lowerRoughness, blendWeight);
        secondaryMatterClass = lowerMatterClass;
        secondaryBlend = blendWeight;
    }

    float subResistance = 0.0;
    float bandPhase = 0.5;
    float partingSeam = 0.0;
    evaluateUnevenSubBedProfile(
        clampedDepthMeters, recipe.pass2Horizons.w, saturate(recipe.pass2And3Carving.x),
        columnContext.strataPhasePrimary, subResistance, bandPhase, partingSeam);

    const float subStrataNyquist =
        1.0 - smoothstep(0.24, 0.58, filterWidthMeters / max(recipe.pass2Horizons.w, 0.35));
    const float hardnessContrast = max(recipe.pass2Horizons.z, 0.0) * subStrataNyquist;
    const float brittlenessContrast = max(recipe.pass2And3Carving.y, 0.0) * subStrataNyquist;
    const float adjustedHardness = saturate(hardness + subResistance * 0.24 * hardnessContrast);
    const float adjustedBrittleness = saturate(brittleness + subResistance * 0.20 * brittlenessContrast);
    const float bedLuminanceModulation = lerp(1.0, lerp(0.84, 1.12, bandPhase), subStrataNyquist);
    const float partingDarkening = lerp(1.0, 0.66, partingSeam * saturate(hardnessContrast * 0.85));

    result.hardness = adjustedHardness;
    result.brittleness = adjustedBrittleness;
    result.linearAlbedoRgb = clamp(albedoRgb * (bedLuminanceModulation * partingDarkening), float3(0.008), float3(0.95));
    result.roughness = saturate(roughness + partingSeam * 0.08);
    result.primaryMatterClass = activeMatterClass;
    result.secondaryMatterClass = secondaryMatterClass;
    result.secondaryMatterBlend = saturate(secondaryBlend);
    result.stratigraphicBandPhase = bandPhase;
    result.partingSeamIntensity = partingSeam;
    return result;
}
