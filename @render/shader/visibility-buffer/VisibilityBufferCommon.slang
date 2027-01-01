// Shared Visibility Buffer constants, 16-byte std140 C++/Slang structs, octahedral/half/unorm packers,
// reversed-Z linear depth conversion, and cancellation-free inverse gnomonic chart reconstruction.
// References: Burns & Hunt (2013); Cigolle et al. (2014) (docs/credits.md).
#pragma once

static const uint visibilityChannelEmptySky = 0u;
static const uint visibilityChannelGpuTerrainMeshlet = 1u;
static const uint visibilityChannelProceduralArchetypeMeshlet = 2u;
static const uint visibilityChannelOpaqueFluid = 4u;
static const uint visibilityChannelDynamicSurfaceVoxel = 5u;
static const uint visibilityChannelSparseSignedDistanceField = 6u;
static const uint visibilityChannelThreeDimensionalSurfel = 7u;

static const uint visibilityChannelShiftBits = 29u;
static const uint visibilityDrawIdentifierMask = 0x1FFFFFFFu;
static const uint dynamicVoxelPrimitiveBitCount = 12u;

// Matches C++ VisibilityDrawRecord (16 bytes, std140).
struct VisibilityDrawRecord {
    uint firstVertexOrInstanceOffset;
    uint firstIndexOffset;
    uint channelAndCategoryCode;
    uint reservedPadding;
};

// Matches C++ VisibilityDrawPushUniforms (16 bytes, std140).
struct VisibilityDrawPushUniforms {
    uint packedChannelAndDrawHeader;
    uint firstVertexOrInstanceOffset;
    uint categoryCodeOrPrimitiveBits;
    uint reservedPadding;
};

// Matches C++ VisibilityCameraFrameUniforms (112 bytes, std140).
struct VisibilityCameraFrameUniforms {
    float4 viewLookAndNearPlaneMeters;
    float4 viewRightScaledAndFarPlaneMeters;
    float4 viewUpScaledAndReserved;
    float4 viewportOriginAndInverseSize;
    uint4 targetAndViewportDimensions;
    uint4 viewportExtentAndReserved;
    // xy: sub-pixel Halton jitter in normalized device coordinates, zw: sub-pixel jitter in viewport pixels.
    float4 subPixelJitterNormalizedDeviceAndPixels;
};

// Compact 32-byte (2 x uint4) unified resolved surface shading sample shared across all opaque channels
// (Band B/C GPU Meshlets, OpaqueFluid, DynamicSurfaceVoxel, Band A Sparse SDF, and Band A 3D Surfels).
struct ResolvedSurfaceSample {
    // x: snorm16x2 octahedral world normal,
    // y: gamma-2 unorm8x3 linear albedo RGB (range [0, 1.5]) | (unorm8 bakedOcclusion << 24),
    // z: unorm8x4 channel-specific optical parameters,
    // w: f16 temperatureKelvin | (unorm8 fractureProximity << 16) | (1b moltenFlag << 24) | (3b channelId << 25).
    uint4 word0;
    // Terrain (Ch 1 & 6): x = f16x2(horizontalFootprint, verticalFootprint),
    //   y = f16x2(stratigraphicHeightOffset, analyticalScaledCurvature),
    //   z = primaryMatterClass(5b) | (secondaryMatterClass(5b) << 5) | (unorm6 secondaryMatterBlend << 10) |
    //       (coneShadow(8b) << 16) | (coneOcclusion(8b) << 24),
    //   w = snorm8x3 stratigraphicGradientChart + unorm8 dipExposure.
    // OpaqueFluid (Ch 4): x = f16x2(horizontalFootprint, minorFootprint),
    //   y = f16x2(materialDerivativeX.xz), z = f16x2(materialDerivativeY.xz), w = 0.
    // Surfel (Ch 7): x = f16x2(surfaceWetness, unresolvedNormalVariance), yzw = 0.
    // DynamicVoxel (Ch 5): xyzw = 0.
    uint4 word1;
};

static const float resolvedSampleMaximumAlbedoScale = 1.5;

uint packGamma2AlbedoAndOcclusionUnorm8x4(float3 linearAlbedoRgb, float bakedOcclusion) {
    const float3 encodedAlbedo = sqrt(saturate(max(linearAlbedoRgb, float3(0.0, 0.0, 0.0)) *
                                               (1.0 / resolvedSampleMaximumAlbedoScale)));
    const uint4 quantized = uint4(round(float4(encodedAlbedo, saturate(bakedOcclusion)) * 255.0));
    return (quantized.x & 0xFFu) | ((quantized.y & 0xFFu) << 8u) | ((quantized.z & 0xFFu) << 16u) |
           ((quantized.w & 0xFFu) << 24u);
}

void unpackGamma2AlbedoAndOcclusionUnorm8x4(uint packedWord, out float3 linearAlbedoRgbOut,
                                            out float bakedOcclusionOut) {
    const float3 encodedAlbedo = float3(
        float(packedWord & 0xFFu), float((packedWord >> 8u) & 0xFFu), float((packedWord >> 16u) & 0xFFu)) *
        (1.0 / 255.0);
    linearAlbedoRgbOut = (encodedAlbedo * encodedAlbedo) * resolvedSampleMaximumAlbedoScale;
    bakedOcclusionOut = float((packedWord >> 24u) & 0xFFu) * (1.0 / 255.0);
}

uint packResolvedSampleTemperatureAndChannel(float temperatureKelvin, float fractureProximity, bool moltenPlateFlag,
                                             uint channelIdentifier) {
    const uint halfTemperature = f32tof16(clamp(temperatureKelvin, 0.0, 65000.0)) & 0xFFFFu;
    const uint quantizedFracture = uint(round(saturate(fractureProximity) * 255.0)) & 0xFFu;
    const uint moltenBit = moltenPlateFlag ? (1u << 24u) : 0u;
    const uint channelBits = (channelIdentifier & 0x7u) << 25u;
    return halfTemperature | (quantizedFracture << 16u) | moltenBit | channelBits;
}

uint unpackResolvedSampleChannelIdentifier(uint packedTemperatureAndChannelWord) {
    return (packedTemperatureAndChannelWord >> 25u) & 0x7u;
}

// Zero-overhead 5-bit/5-bit/6-bit matter-class packer in word1.z[0..15] (preserves word1.z[16..31] cone lighting).
uint packResolvedMatterClassesAndBlend(uint primaryMatterClass, uint secondaryMatterClass, float secondaryMatterBlend) {
    const uint quantizedBlend = uint(round(saturate(secondaryMatterBlend) * 63.0)) & 0x3Fu;
    return (primaryMatterClass & 0x1Fu) | ((secondaryMatterClass & 0x1Fu) << 5u) | (quantizedBlend << 10u);
}

void unpackResolvedMatterClassesAndBlend(uint packedWord, out uint primaryMatterClassOut,
                                         out uint secondaryMatterClassOut, out float secondaryMatterBlendOut) {
    primaryMatterClassOut = packedWord & 0x1Fu;
    secondaryMatterClassOut = (packedWord >> 5u) & 0x1Fu;
    secondaryMatterBlendOut = float((packedWord >> 10u) & 0x3Fu) * (1.0 / 63.0);
}

uint packHalf2Words(float2 values) {
    const float2 clampedValues = clamp(values, float2(-65000.0, -65000.0), float2(65000.0, 65000.0));
    return (f32tof16(clampedValues.x) & 0xFFFFu) | ((f32tof16(clampedValues.y) & 0xFFFFu) << 16u);
}

float2 unpackHalf2Words(uint packedWord) {
    return float2(f16tof32(packedWord & 0xFFFFu), f16tof32((packedWord >> 16u) & 0xFFFFu));
}

uint packUnorm8x4Words(float4 values) {
    const uint4 quantized = uint4(round(saturate(values) * 255.0));
    return (quantized.x & 0xFFu) | ((quantized.y & 0xFFu) << 8u) | ((quantized.z & 0xFFu) << 16u) |
           ((quantized.w & 0xFFu) << 24u);
}

float4 unpackUnorm8x4Words(uint packedWord) {
    return float4(float(packedWord & 0xFFu), float((packedWord >> 8u) & 0xFFu), float((packedWord >> 16u) & 0xFFu),
                  float((packedWord >> 24u) & 0xFFu)) *
           (1.0 / 255.0);
}

uint packOctahedralUnitNormalSnorm16(float3 unitNormal) {
    const float componentAbsoluteSum = abs(unitNormal.x) + abs(unitNormal.y) + abs(unitNormal.z);
    float3 projected = componentAbsoluteSum > 1.0e-7 ? (unitNormal / componentAbsoluteSum) : float3(0.0, 1.0, 0.0);
    float2 octahedral = projected.xz;
    if (projected.y < 0.0) {
        octahedral = (1.0 - abs(octahedral.yx)) *
                     float2(octahedral.x >= 0.0 ? 1.0 : -1.0, octahedral.y >= 0.0 ? 1.0 : -1.0);
    }
    const int2 quantized = int2(round(clamp(octahedral, float2(-1.0, -1.0), float2(1.0, 1.0)) * 32767.0));
    return (uint(quantized.x) & 0xFFFFu) | ((uint(quantized.y) & 0xFFFFu) << 16u);
}

float3 unpackOctahedralUnitNormalSnorm16(uint packedWord) {
    const int signedX = (int(packedWord << 16u)) >> 16;
    const int signedY = (int(packedWord)) >> 16;
    const float2 octahedral = clamp(float2(float(signedX), float(signedY)) * (1.0 / 32767.0), float2(-1.0, -1.0),
                                    float2(1.0, 1.0));
    float3 normal = float3(octahedral.x, 1.0 - abs(octahedral.x) - abs(octahedral.y), octahedral.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) *
                              float2(normal.x >= 0.0 ? 1.0 : -1.0, normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    return normalize(normal);
}

uint packSignedVectorAndUnorm8(float3 vectorValue, float maximumComponentScale, float scalarWeight) {
    const float3 normalizedVector = clamp(vectorValue / max(maximumComponentScale, 1.0e-5), float3(-1.0), float3(1.0));
    const int3 quantizedVector = int3(round(normalizedVector * 127.0));
    const uint quantizedWeight = uint(round(saturate(scalarWeight) * 255.0));
    return (uint(quantizedVector.x) & 0xFFu) | ((uint(quantizedVector.y) & 0xFFu) << 8u) |
           ((uint(quantizedVector.z) & 0xFFu) << 16u) | ((quantizedWeight & 0xFFu) << 24u);
}

void unpackSignedVectorAndUnorm8(uint packedWord, float maximumComponentScale, out float3 vectorValueOut,
                                 out float scalarWeightOut) {
    const int signedX = (int(packedWord << 24u)) >> 24;
    const int signedY = (int(packedWord << 16u)) >> 24;
    const int signedZ = (int(packedWord << 8u)) >> 24;
    vectorValueOut = float3(float(signedX), float(signedY), float(signedZ)) * (maximumComponentScale / 127.0);
    scalarWeightOut = float((packedWord >> 24u) & 0xFFu) * (1.0 / 255.0);
}

float convertVisibilityDepthToLinearMeters(float deviceDepth, float nearPlaneMeters, float farPlaneMeters) {
    return (nearPlaneMeters * farPlaneMeters) /
           max(nearPlaneMeters + deviceDepth * (farPlaneMeters - nearPlaneMeters), 1.0e-7);
}

// Cancellation-free inverse of projectPlanetChartPointToEyeRelativeMeters (sub-millimeter accurate from 0 m to 200 km).
float3 reconstructChartCoordinatesFromEyeRelative(float3 eyeRelativePointMeters, float4 eyeMetersAndRadius) {
    const float planetRadiusMeters = max(eyeMetersAndRadius.w, 1.0);
    const float projectedX = eyeRelativePointMeters.x + eyeMetersAndRadius.x;
    const float projectedY = eyeRelativePointMeters.y + eyeMetersAndRadius.y;
    const float projectedZ = eyeRelativePointMeters.z + eyeMetersAndRadius.z;
    const float radialDenominator = max(planetRadiusMeters + projectedY, 1.0);
    const float2 scaledChart = float2(projectedX, projectedZ) / radialDenominator;
    const float2 chartMeters = scaledChart * planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float radialDropFactor = squaredOffset / (lengthFactor * (1.0 + lengthFactor));
    const float elevationMeters = (projectedY + planetRadiusMeters * radialDropFactor) / max(1.0 - radialDropFactor, 1.0e-4);
    return float3(chartMeters.x, elevationMeters, chartMeters.y);
}
