// Shared VolumeStack Pass 2 stratigraphy types, buffer loaders, sub-bed profile, and horizon bracket helpers.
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
    const float transitionWidth = 0.30;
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
