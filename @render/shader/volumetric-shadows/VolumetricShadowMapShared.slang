// Shared constants, std140 structures, portable uint32<->half2 packers, and zero-copy storage-buffer readers for
// the 2-cascade 256x256x2 2-channel Exponential / Beer Volumetric Shadow Map (512.25 KiB single binding).
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020) (docs/credits.md).
#pragma once

#include "volumetric-clouds/VolumetricCloudAdvectionShared.slang"
#include "world/AtmosphericOpticalUniforms.slang"

static const uint volumetricBeerShadowResolutionTexels = 256u;
static const uint volumetricBeerShadowCascadeCount = 2u;
static const uint volumetricBeerShadowHeaderWordCount = 64u;
static const uint volumetricBeerShadowTexelsPerCascade = 65536u;
static const uint volumetricBeerShadowMaximumPlumes = 16u;
static const uint volumetricBeerShadowWordsPerPlume = 7u;
static const float volumetricBeerShadowDepthQuarterMetersScale = 0.25;
static const float volumetricBeerShadowDepthMetersFromQuarter = 4.0;
static const float volumetricBeerShadowNoOccluderQuarterMeters = -30000.0;

struct VolumetricBeerShadowHeader {
    float4 lightRightWorldAndCascadeZeroHalfExtent;
    float4 lightUpWorldAndCascadeOneHalfExtent;
    float4 lightDirectionWorldAndActiveFlag;
    float4 cascadeZeroOriginAndSpanMeters;
    float4 cascadeOneOriginAndOvercastMetrics;
    float4 chartEastWorldAndPlanetRadius;
    float4 chartUpWorldAndCloudBaseAltitude;
    float4 chartSouthWorldAndCloudTopAltitude;
    float4 observerWorldPositionAndCloudCoverage;
    float4 localObserverChartAndPlumeCount;
    float4 terrainBounceMeanRadianceAndAlbedo;
    float4 reservedHeaderPadding[5];
};

struct VolumetricBeerShadowBakeUniforms {
    VolumetricBeerShadowHeader header;
    AtmosphericOpticalUniforms atmosphericOptics;
    VolumetricCloudAdvectionSamplingUniforms advectionSampling;
    float4 packedPlumeWords[volumetricBeerShadowMaximumPlumes * volumetricBeerShadowWordsPerPlume];
};

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer VolumetricBeerShadowReadBuffer;

uint loadVolumetricBeerShadowWord(VolumetricBeerShadowReadBuffer shadowBuffer, uint wordIndex) {
    return shadowBuffer.Load(wordIndex * 4u);
}

float4 loadVolumetricBeerShadowHeaderVector(VolumetricBeerShadowReadBuffer shadowBuffer, uint vectorIndex) {
    return asfloat(shadowBuffer.Load4(vectorIndex * 16u));
}
#else
typedef StructuredBuffer<uint> VolumetricBeerShadowReadBuffer;

uint loadVolumetricBeerShadowWord(VolumetricBeerShadowReadBuffer shadowBuffer, uint wordIndex) {
    return shadowBuffer[wordIndex];
}

float4 loadVolumetricBeerShadowHeaderVector(VolumetricBeerShadowReadBuffer shadowBuffer, uint vectorIndex) {
    const uint baseWord = vectorIndex * 4u;
    return float4(
        asfloat(shadowBuffer[baseWord + 0u]),
        asfloat(shadowBuffer[baseWord + 1u]),
        asfloat(shadowBuffer[baseWord + 2u]),
        asfloat(shadowBuffer[baseWord + 3u])
    );
}
#endif

uint packVolumetricBeerShadowTexel(float frontDepthQuarterMeters, float totalOpticalDepth) {
    const float clampedDepth = clamp(frontDepthQuarterMeters, -32000.0, 32000.0);
    const float clampedOpticalDepth = clamp(totalOpticalDepth, 0.0, 32.0);
    return (f32tof16(clampedDepth) & 0xFFFFu) | ((f32tof16(clampedOpticalDepth) & 0xFFFFu) << 16u);
}

float2 unpackVolumetricBeerShadowTexel(uint packedWord) {
    return float2(f16tof32(packedWord & 0xFFFFu), f16tof32((packedWord >> 16u) & 0xFFFFu));
}
