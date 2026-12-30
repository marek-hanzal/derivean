// Shared Visibility Buffer constants, 16-byte std140 C++/Slang structs, octahedral/half/unorm packers,
// reversed-Z linear depth conversion, and cancellation-free inverse gnomonic chart reconstruction.
// References: Burns & Hunt (2013); Cigolle et al. (2014) (docs/credits.md).
#pragma once

static const uint visibilityChannelEmptySky = 0u;
static const uint visibilityChannelCdlodTerrain = 1u;
static const uint visibilityChannelVolumetricTerrain = 2u;
static const uint visibilityChannelArchetypeInstance = 3u;
static const uint visibilityChannelOpaqueFluid = 4u;
static const uint visibilityChannelDynamicSurfaceVoxel = 5u;
static const uint visibilityChannelSparseSignedDistanceField = 6u;
static const uint visibilityChannelThreeDimensionalSurfel = 7u;

static const uint visibilityChannelShiftBits = 29u;
static const uint visibilityDrawIdentifierMask = 0x1FFFFFFFu;
static const uint archetypeInstancePrimitiveBitCount = 10u;
static const uint dynamicVoxelPrimitiveBitCount = 12u;

// Matches C++ VisibilityDrawRecord (32 bytes, std140).
struct VisibilityDrawRecord {
    uint firstVertexOrInstanceOffset;
    uint firstIndexOffset;
    uint channelAndCategoryCode;
    float observerAltitudeMeters;
    float morphStartDistanceMeters;
    float morphEndDistanceMeters;
    float observerChartEastMeters;
    float observerChartSouthMeters;
};

// Matches C++ VisibilityDrawPushUniforms (32 bytes, std140).
struct VisibilityDrawPushUniforms {
    uint packedChannelAndDrawHeader;
    uint firstVertexOrInstanceOffset;
    uint categoryCodeOrPrimitiveBits;
    float observerAltitudeMeters;
    float morphStartDistanceMeters;
    float morphEndDistanceMeters;
    float observerChartEastMeters;
    float observerChartSouthMeters;
};

// Matches C++ VisibilityCameraFrameUniforms (96 bytes, std140).
struct VisibilityCameraFrameUniforms {
    float4 viewLookAndNearPlaneMeters;
    float4 viewRightScaledAndFarPlaneMeters;
    float4 viewUpScaledAndReserved;
    float4 viewportOriginAndInverseSize;
    uint4 targetAndViewportDimensions;
    uint4 viewportExtentAndReserved;
};

// Compact 48-byte (3 x uint4) unified resolved surface shading sample shared across all opaque channels
// (CDLOD, Volumetric, ArchetypeInstance, OpaqueFluid, DynamicSurfaceVoxel, and future SDF/Surfels).
struct ResolvedSurfaceSample {
    // x: snorm16x2 octahedral world normal, y: f16x2 albedo RG, z: f16x2 (albedo B, bakedOcclusion),
    // w: unorm8x4 channel-specific optical parameters.
    uint4 word0;
    // x: f16x2 (horizontalFootprint, verticalFootprint), y: f16x2 (isotropicFootprint, analyticalScaledCurvature),
    // z: f16 temperatureKelvin | (unorm8 moltenFlag << 16) | (unorm8 fractureProximity << 24),
    // w: f16x2 (stratigraphicHeightOffset, stratigraphicFootprint) [or OpaqueFluid materialDerivativeX.xz].
    uint4 word1;
    // x: unorm8x4 material weights 0..3, y: unorm8x4 material weights 4..7,
    // z: unorm8x3 material weights 8..10 | (channelIdentifier << 24),
    // w: snorm8x3 stratigraphicGradient + unorm8 dipExposure [or OpaqueFluid materialDerivativeY.xz].
    uint4 word2;
};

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
    const float normSum = abs(unitNormal.x) + abs(unitNormal.y) + abs(unitNormal.z);
    float3 projected = normSum > 1.0e-7 ? (unitNormal / normSum) : float3(0.0, 1.0, 0.0);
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

uint packSignedVectorAndUnorm8(float3 vectorValue, float maxComponentScale, float scalarWeight) {
    const float3 normalizedVector = clamp(vectorValue / max(maxComponentScale, 1.0e-5), float3(-1.0), float3(1.0));
    const int3 quantizedVector = int3(round(normalizedVector * 127.0));
    const uint quantizedWeight = uint(round(saturate(scalarWeight) * 255.0));
    return (uint(quantizedVector.x) & 0xFFu) | ((uint(quantizedVector.y) & 0xFFu) << 8u) |
           ((uint(quantizedVector.z) & 0xFFu) << 16u) | ((quantizedWeight & 0xFFu) << 24u);
}

void unpackSignedVectorAndUnorm8(uint packedWord, float maxComponentScale, out float3 vectorValueOut,
                                 out float scalarWeightOut) {
    const int signedX = (int(packedWord << 24u)) >> 24;
    const int signedY = (int(packedWord << 16u)) >> 24;
    const int signedZ = (int(packedWord << 8u)) >> 24;
    vectorValueOut = float3(float(signedX), float(signedY), float(signedZ)) * (maxComponentScale / 127.0);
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
