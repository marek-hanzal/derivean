// Portable 3-backend (Metal simd_*, DXIL SM 6.2 WaveActive*, SPIR-V 1.4 OpGroupNonUniform*) SIMD wave/subgroup
// 32x32 TBDR-aligned screen-tile classification schema and helpers for Deferred Visibility Buffer shading (<= 235 lines).
// References: Karis, Stubbe & Wihlidal (2021) UE5 Nanite; Sousa, Geffroy & Lazarov (2020) id Tech 7; Slang Wave Ops
// (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/PhysicalBlackbodyCommon.slang"

static const uint deferredShadingTileSizePixels = 32u;
static const uint deferredTileBinFastVirtualTerrain = 0u;
static const uint deferredTileBinFastDrySingleHorizontal = 1u;
static const uint deferredTileBinFastDryDualHorizontal = 2u;
static const uint deferredTileBinFastWetSingleHorizontal = 3u;
static const uint deferredTileBinFastDryTriplanar = 4u;
static const uint deferredTileBinGeneral = 5u;
static const uint deferredFullRateTileBinCount = 6u;
static const uint deferredTileBinCoarseFastVirtualTerrain = 6u;
static const uint deferredTileBinCoarseFastDrySingleHorizontal = 7u;
static const uint deferredTileBinCoarseFastDryDualHorizontal = 8u;
static const uint deferredTileBinCoarseFastWetSingleHorizontal = 9u;
static const uint deferredTileBinCoarseFastDryTriplanar = 10u;
static const uint deferredTileBinCoarseGeneral = 11u;
static const uint deferredTileBinCoarseVrsComposite = 12u;
static const uint deferredTileBinCount = 13u;

static const uint deferredTileNonUniformMatterClassSentinel = 31u;
static const uint deferredTileMetadataAllLanesValidBit = 1u << 10u;
static const uint deferredTileMetadataHasCurvatureBit = 1u << 11u;

static const uint deferredWaveFeatureWetness = 1u << 0u;
static const uint deferredWaveFeatureWaterContact = 1u << 1u;
static const uint deferredWaveFeatureCryosphere = 1u << 2u;
static const uint deferredWaveFeatureThermalEmission = 1u << 3u;
static const uint deferredWaveFeatureCurvature = 1u << 4u;
static const uint deferredWaveFeatureSteepSlope = 1u << 5u;
static const uint deferredWaveFeatureNonHorizontalTriplanar = 1u << 6u;
static const uint deferredWaveFeatureNearGlintDistance = 1u << 7u;
static const uint deferredWaveFeatureNonZeroSecondaryBlend = 1u << 8u;
static const uint deferredWaveFeatureColdNearSurface = 1u << 9u;
static const uint deferredWaveFeatureDirectMoonVisible = 1u << 10u;
static const uint deferredWaveFeatureNotFullVirtualTerrain = 1u << 11u;
static const uint deferredWaveFeatureHasAnyVirtualTerrain = 1u << 12u;

// Matches C++ DeferredTileClassificationUniforms (160 bytes, std140).
struct DeferredTileClassificationUniforms {
    // x: tileCapacityPerBin, y: tileGridWidth, z: tileGridHeight,
    // w: flags (bit 0: variableRateShadingEnabled, bit 1: hasValidPreviousCamera, bit 2: aerialLookupActive,
    //           bit 3: contactShadowsActive).
    uint4 dimensionsAndCapacity;
    float4x4 previousUnjitteredViewProjection;
    // xyz: cameraDisplacementProjectedMeters (currentEye - previousEye), w: foveaNormalizedRadius.
    float4 cameraDisplacementAndFoveaRadius;
    // x: motionThresholdPixels, y: fogTransmittanceThreshold, zw: currentJitterViewportCoordinates.
    float4 variableRateThresholdsAndJitter;
    AtmosphereLookupSamplingUniforms atmosphereLookup;
};

// Matches C++ DeferredTileDispatchUniforms (16 bytes, std140).
struct DeferredTileDispatchUniforms {
    // x: tileListBaseOffset, y: tileSizePixels, z: coarseHalfResolutionMode (0 or 1), w: reserved.
    uint4 dispatchRangeAndTileSize;
};

uint packDeferredClassifiedTileRecord(
    uint tileCoordinateX, uint tileCoordinateY, uint uniformPrimaryMatterClass, uint uniformSecondaryMatterClass,
    bool allLanesValid, bool hasCurvature
) {
    const uint clampedTileX = tileCoordinateX & 0x3FFu;
    const uint clampedTileY = tileCoordinateY & 0x3FFu;
    const uint primaryField = uniformPrimaryMatterClass & 0x1Fu;
    const uint secondaryField = uniformSecondaryMatterClass & 0x1Fu;
    const uint validBit = allLanesValid ? (1u << 30u) : 0u;
    const uint curvatureBit = hasCurvature ? (1u << 31u) : 0u;
    return clampedTileX | (clampedTileY << 10u) | (primaryField << 20u) | (secondaryField << 25u) | validBit |
           curvatureBit;
}

uint2 unpackDeferredClassifiedTileCoordinate(uint packedTileRecord) {
    return uint2(packedTileRecord & 0x3FFu, (packedTileRecord >> 10u) & 0x3FFu);
}

uint unpackDeferredClassifiedTileMetadata(uint packedTileRecord) {
    return (packedTileRecord >> 20u) & 0xFFFu;
}

uint extractTileUniformPrimaryMatterClass(uint packedTileMetadata) {
    return packedTileMetadata & 0x1Fu;
}

uint extractTileUniformSecondaryMatterClass(uint packedTileMetadata) {
    return (packedTileMetadata >> 5u) & 0x1Fu;
}

bool extractTileAllLanesValidFlag(uint packedTileMetadata) {
    return (packedTileMetadata & deferredTileMetadataAllLanesValidBit) != 0u;
}

bool extractTileHasCurvatureFlag(uint packedTileMetadata) {
    return (packedTileMetadata & deferredTileMetadataHasCurvatureBit) != 0u;
}

// Resolves a wave-uniform matter class bitmask (28 classes fit in a single 32-bit uint) into either the exact uniform
// class index (0..27) or deferredTileNonUniformMatterClassSentinel (31) when multiple classes coexist.
uint resolveUniformMatterClassFromBitMask(uint matterClassBitMask) {
    if (matterClassBitMask != 0u && ((matterClassBitMask & (matterClassBitMask - 1u)) == 0u)) {
        return firstbitlow(matterClassBitMask);
    }
    return deferredTileNonUniformMatterClassSentinel;
}

// Checks once per tile whether any matter class present in the 32-bit bitmask carries cryosphere cover (100% data-driven).
bool hasAnyCryosphereMatterClassInBitMask(uint matterClassBitMask) {
    uint remainingMask = matterClassBitMask & ((1u << surfaceMatterClassCount) - 1u);
    while (remainingMask != 0u) {
        const uint classIndex = firstbitlow(remainingMask);
        if (lookupSurfaceMatterOpticalRow(classIndex).cryosphereCoverFlag > 0.0) {
            return true;
        }
        remainingMask &= remainingMask - 1u;
    }
    return false;
}

bool isVirtualTerrainLevelResidentInClassifier(
    VirtualTerrainStateReadBuffer stateBuffer, VirtualTerrainPageTableReadBuffer pageTableBuffer,
    float levelZeroTexelMeters, int clipmapLevel, float2 chartEastSouthMeters
) {
    const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, clipmapLevel);
    const int2 globalPage = int2(floor(chartEastSouthMeters * inversePageMeters));
    const int2 minimumWindowPage = loadVirtualTerrainClipmapMinimumPage(stateBuffer, clipmapLevel);
    if (!isVirtualTerrainPageInsideWindow(globalPage, minimumWindowPage, 0)) {
        return false;
    }
    const uint slotIndex = computeVirtualTerrainSlotIndex(uint(clipmapLevel), globalPage);
    const uint entry = loadVirtualTerrainPageTableEntry(pageTableBuffer, slotIndex);
    const uint requiredFlags = virtualTerrainFlagAllocated | virtualTerrainFlagResident;
    return (entry & requiredFlags) == requiredFlags;
}

// Classifies a Band B meshlet pixel conservatively as guaranteed full primary-resident SVT hit (HasAny only),
// guaranteed SVT miss (NotFull only), or partial blend/fallback/boundary (HasAny | NotFull -> mixed/general path).
uint evaluateLaneVirtualTerrainResidencyFlags(
    VirtualTerrainStateReadBuffer stateBuffer, VirtualTerrainPageTableReadBuffer pageTableBuffer,
    float4 observerChartAndRange, float4 atlasMetricsAndActiveFlag, ResolvedSurfaceSample sample,
    float3 materialCoordinatesMeters, float normalDotRadialUp, float eyeDistanceMeters
) {
    const float normalUpAbs = max(abs(normalDotRadialUp), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float isotropicFootprintMeters = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    if (eyeDistanceMeters >= observerChartAndRange.w + 0.5 ||
        normalDotRadialUp <= virtualTerrainMinimumUpwardCosine - 0.002 ||
        isotropicFootprintMeters <= virtualTerrainMinimumFootprintMeters - 0.0002) {
        return deferredWaveFeatureNotFullVirtualTerrain;
    }
    int2 primaryGlobalPage = int2(0, 0);
    float unusedCrossFade = 0.0;
    const int optimalLevel = resolveVirtualTerrainClipmapLevelFromBuffer(
        stateBuffer, observerChartAndRange, materialCoordinatesMeters.xz, isotropicFootprintMeters, primaryGlobalPage,
        unusedCrossFade);
    if (optimalLevel < 0) {
        return deferredWaveFeatureNotFullVirtualTerrain;
    }
    const uint requiredFlags = virtualTerrainFlagAllocated | virtualTerrainFlagResident;
    const uint primarySlotIndex = computeVirtualTerrainSlotIndex(uint(optimalLevel), primaryGlobalPage);
    const bool primaryResident =
        (loadVirtualTerrainPageTableEntry(pageTableBuffer, primarySlotIndex) & requiredFlags) == requiredFlags;
    if (primaryResident) {
        const bool guaranteedFullBlend =
            (eyeDistanceMeters < atlasMetricsAndActiveFlag.z - 0.5) &&
            (normalDotRadialUp > virtualTerrainFullBlendUpwardCosine + 0.002) &&
            (isotropicFootprintMeters > virtualTerrainFullBlendFootprintMeters + 0.0002);
        return guaranteedFullBlend
            ? deferredWaveFeatureHasAnyVirtualTerrain
            : (deferredWaveFeatureHasAnyVirtualTerrain | deferredWaveFeatureNotFullVirtualTerrain);
    }
    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const int maximumFallbackLevel = min(optimalLevel + 2, int(virtualTerrainClipmapLevelCount) - 1);
    for (int candidateLevel = optimalLevel + 1; candidateLevel <= maximumFallbackLevel; ++candidateLevel) {
        if (isVirtualTerrainLevelResidentInClassifier(stateBuffer, pageTableBuffer, levelZeroTexelMeters,
                                                      candidateLevel, materialCoordinatesMeters.xz)) {
            return deferredWaveFeatureHasAnyVirtualTerrain | deferredWaveFeatureNotFullVirtualTerrain;
        }
    }
    return deferredWaveFeatureNotFullVirtualTerrain;
}

// Evaluates per-lane non-SVT terrain feature flags for the SIMD wave/subgroup tile classifier using fast exact bounds.
uint evaluateDeferredTerrainLaneFeatureFlags(
    ResolvedSurfaceSample sample, uint clampedPrimaryClass, uint clampedSecondaryClass, float secondaryMatterBlend,
    float3 surfaceNormalUnit, float3 radialUpUnit, float normalDotRadialUp, float linearViewDepthMeters,
    float3 surfaceOffsetFromEyeMeters
) {
    uint laneFlags = 0u;
    if (((sample.word0.z >> 8u) & 0xFFu) != 0u) {
        laneFlags |= deferredWaveFeatureWetness;
    }
    if (((sample.word0.z >> 24u) & 0xFFu) != 0u) {
        laneFlags |= deferredWaveFeatureWaterContact;
    }
    if ((secondaryMatterBlend > 0.0) && (clampedSecondaryClass != clampedPrimaryClass)) {
        laneFlags |= deferredWaveFeatureNonZeroSecondaryBlend;
    }
    const float analyticalScaledCurvature = unpackHalf2Words(sample.word1.y).y;
    if (abs(analyticalScaledCurvature) > 0.04) {
        laneFlags |= deferredWaveFeatureCurvature;
    }
    if (normalDotRadialUp < 0.76) {
        laneFlags |= deferredWaveFeatureSteepSlope;
    }
    // Exact triplanar Y-only test: matches sampleCachedProceduralPbrTriplanar prunedWeights (x <= 0.12 && z <= 0.12).
    const float absoluteNormalDotRadialUp = abs(normalDotRadialUp);
    if (absoluteNormalDotRadialUp < 0.70) {
        laneFlags |= deferredWaveFeatureNonHorizontalTriplanar;
    } else if (absoluteNormalDotRadialUp < 0.831) {
        const float3 eastTangentRaw = float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x;
        const float3 eastTangentUnit = eastTangentRaw * rsqrt(max(dot(eastTangentRaw, eastTangentRaw), 1.0e-8));
        const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
        const float3 absoluteChartNormal = max(
            abs(float3(dot(surfaceNormalUnit, eastTangentUnit), normalDotRadialUp,
                       dot(surfaceNormalUnit, southTangentUnit))),
            float3(1.0e-4, 1.0e-4, 1.0e-4));
        const float3 squaredNormal = absoluteChartNormal * absoluteChartNormal;
        const float3 sharpWeights = squaredNormal * squaredNormal * absoluteChartNormal;
        const float weightSum = max(sharpWeights.x + sharpWeights.y + sharpWeights.z, 1.0e-5);
        if (max(sharpWeights.x, sharpWeights.z) > 0.12 * weightSum) {
            laneFlags |= deferredWaveFeatureNonHorizontalTriplanar;
        }
    }
    // Since length(eyeRelativeRay) >= 1.0, linearViewDepthMeters >= 60.0 guarantees eyeDistanceMeters >= 60.0 (zero sqrt).
    if (linearViewDepthMeters < 60.0 && dot(surfaceOffsetFromEyeMeters, surfaceOffsetFromEyeMeters) < 3600.0) {
        laneFlags |= deferredWaveFeatureNearGlintDistance;
        const float surfaceTemperatureKelvin = f16tof32(sample.word0.w & 0xFFFFu);
        if (surfaceTemperatureKelvin < 276.5) {
            laneFlags |= deferredWaveFeatureColdNearSurface;
        }
    }
    return laneFlags;
}
