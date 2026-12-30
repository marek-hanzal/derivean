// Shared 16-byte compact 3D Surfel GPU schema, bit-exact world-locked prefix-rank hashing, and brick-local packing
// helpers shared across scatter, culling, 2-subpass rasterizer, 16x16 tile rasterizer, and Channel 7 resolve.
// References: Zwicker et al. (2001); Evans (2015); Cigolle et al. (2014) (docs/credits.md).
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/SparseSdfSharedTypes.slang"
#include "visibility-buffer/VisibilityBarycentricCommon.slang"

static const uint gpuSurfelSlotsPerBrick = 64u;
static const uint gpuSurfelPoolCapacity = sparseSdfTotalBrickSlotCapacity * gpuSurfelSlotsPerBrick;
static const uint gpuSurfelMaximumSmallVisibleCount = 262144u;
static const uint gpuSurfelTileSizePixels = 16u;
static const uint gpuSurfelMaximumEntriesPerTile = 128u;
static const uint gpuSurfelRecordByteStride = 16u;
static const uint gpuSurfelBrickMetadataByteStride = 32u;
static const uint gpuSurfelBrickSummaryByteStride = 16u;
static const uint gpuSurfelBrickSlotOriginByteStride = 16u;

static const uint gpuSurfelShapeProfileCushion = 0u;
static const uint gpuSurfelShapeProfileFoliageTuft = 1u;
static const uint gpuSurfelShapeProfileGranularClast = 2u;
static const uint gpuSurfelShapeProfileSurfaceMat = 3u;

static const float gpuSurfelMinimumRadiusMeters = 0.015;
static const float gpuSurfelMaximumRadiusMeters = 0.420;
static const float gpuSurfelMinimumAspectRatio = 0.18;
static const float gpuSurfelMaximumAspectRatio = 2.00;
static const float gpuSurfelMinimumRoughness = 0.15;
static const float gpuSurfelMaximumRoughness = 0.98;
static const float gpuSurfelMinimumSmallRasterRadiusPixels = 0.85;

// Matches C++ GpuSurfelRecord (16 bytes, 4 x uint32, zero float3, identical stride across Metal/DXIL/SPIR-V).
// packedBrickLocalPosition encodes 11b X | 10b Y | 11b Z over [-0.50*edge, +1.50*edge] (sub-1 mm on Ring 0).
struct GpuSurfelRecord {
    uint packedBrickLocalPosition;
    uint packedChartNormalSnorm16x2;
    uint packedGeometryAndFlags;
    uint packedOpticsAndCompliance;
};

// Matches C++ GpuSurfelBrickMetadata (32 bytes, 2 x 16B std140).
struct GpuSurfelBrickMetadata {
    float4 brickOriginChartAndEdgeMeters;
    uint4 slotAndRingMetadata;
};

// Matches C++ GpuSurfelBrickSummary (16 bytes, std140).
struct GpuSurfelBrickSummary {
    uint4 surfelCountAndElevationBounds;
};

// Matches C++ GpuSurfelFrameUniforms (272 bytes, 17 x 16B std140).
struct GpuSurfelFrameUniforms {
    float4x4 viewProjection;
    float4 frustumPlanes[6];
    float4 eyeProjectedMetersAndRadius;
    float4 observerChartAndElapsedSeconds;
    float4 hiZViewportOriginAndScaleNormalized;
    float4 nearFarAndWindParameters;
    uint4 viewportDimensionsAndTileGrid;
    uint4 targetAndHiZDimensions;
    uint4 countsAndHiZMipCount;
};

// Matches C++ GpuSurfelResetUniforms (16 bytes, std140).
struct GpuSurfelResetUniforms {
    uint4 resetCounts;
};

struct UnpackedGpuSurfel {
    float3 chartPositionMeters;
    float3 chartNormalUnit;
    float radiusMeters;
    float aspectRatio;
    float azimuthRadians;
    uint shapeProfileCode;
    uint ringIndex;
    bool organicFoliage;
    bool active;
    float3 linearAlbedoRgb;
    float roughness;
    float complianceOrWetness;
};

GpuSurfelRecord makeInactiveGpuSurfelRecord() {
    GpuSurfelRecord record;
    record.packedBrickLocalPosition = 0u;
    record.packedChartNormalSnorm16x2 = 0u;
    record.packedGeometryAndFlags = 0u;
    record.packedOpticsAndCompliance = 0u;
    return record;
}

GpuSurfelRecord packGpuSurfelRecordLocal(UnpackedGpuSurfel surfel, float3 brickOriginChartMeters, float brickEdgeMeters) {
    GpuSurfelRecord record;
    const float inverseSpan = 1.0 / max(brickEdgeMeters * 2.0, 0.25);
    const float3 normalizedLocal =
        saturate((surfel.chartPositionMeters - (brickOriginChartMeters - float3(0.5 * brickEdgeMeters))) * inverseSpan);
    const uint quantizedX = uint(round(normalizedLocal.x * 2047.0)) & 0x7FFu;
    const uint quantizedY = uint(round(normalizedLocal.y * 1023.0)) & 0x3FFu;
    const uint quantizedZ = uint(round(normalizedLocal.z * 2047.0)) & 0x7FFu;
    record.packedBrickLocalPosition = quantizedX | (quantizedY << 11u) | (quantizedZ << 21u);
    record.packedChartNormalSnorm16x2 = packOctahedralUnitNormalSnorm16(normalize(surfel.chartNormalUnit));

    const float radiusFraction = saturate((surfel.radiusMeters - gpuSurfelMinimumRadiusMeters) /
                                          (gpuSurfelMaximumRadiusMeters - gpuSurfelMinimumRadiusMeters));
    const float aspectFraction = saturate((surfel.aspectRatio - gpuSurfelMinimumAspectRatio) /
                                          (gpuSurfelMaximumAspectRatio - gpuSurfelMinimumAspectRatio));
    const float azimuthFraction = frac(surfel.azimuthRadians * (1.0 / 6.28318530718));
    const uint quantizedRadius = uint(round(radiusFraction * 1023.0)) & 0x3FFu;
    const uint quantizedAspect = uint(round(aspectFraction * 255.0)) & 0xFFu;
    const uint quantizedAzimuth = uint(round(azimuthFraction * 255.0)) & 0xFFu;
    record.packedGeometryAndFlags =
        quantizedRadius | (quantizedAspect << 10u) | (quantizedAzimuth << 18u) |
        ((surfel.shapeProfileCode & 3u) << 26u) | ((surfel.ringIndex & 3u) << 28u) |
        (surfel.organicFoliage ? (1u << 30u) : 0u) | (surfel.active ? (1u << 31u) : 0u);

    // Gamma-2 square-root encoding preserves 4x precision in dark woodland moss, humus, and mafic clasts.
    const float3 encodedAlbedo = sqrt(saturate(surfel.linearAlbedoRgb));
    const uint redByte = uint(round(encodedAlbedo.x * 255.0)) & 0xFFu;
    const uint greenByte = uint(round(encodedAlbedo.y * 255.0)) & 0xFFu;
    const uint blueByte = uint(round(encodedAlbedo.z * 255.0)) & 0xFFu;
    const float roughnessFraction = saturate((surfel.roughness - gpuSurfelMinimumRoughness) /
                                             (gpuSurfelMaximumRoughness - gpuSurfelMinimumRoughness));
    const uint roughnessNibble = uint(round(roughnessFraction * 15.0)) & 0xFu;
    const uint complianceNibble = uint(round(saturate(surfel.complianceOrWetness) * 15.0)) & 0xFu;
    record.packedOpticsAndCompliance =
        redByte | (greenByte << 8u) | (blueByte << 16u) | (roughnessNibble << 24u) | (complianceNibble << 28u);
    return record;
}

UnpackedGpuSurfel unpackGpuSurfelRecordWithOrigin(GpuSurfelRecord record, float4 brickOriginAndEdgeMeters) {
    UnpackedGpuSurfel surfel;
    const uint packedPosition = record.packedBrickLocalPosition;
    const float3 normalizedLocal = float3(
        float(packedPosition & 0x7FFu) * (1.0 / 2047.0),
        float((packedPosition >> 11u) & 0x3FFu) * (1.0 / 1023.0),
        float((packedPosition >> 21u) & 0x7FFu) * (1.0 / 2047.0));
    const float brickEdgeMeters = brickOriginAndEdgeMeters.w;
    surfel.chartPositionMeters =
        brickOriginAndEdgeMeters.xyz + (normalizedLocal * 2.0 - float3(0.5, 0.5, 0.5)) * brickEdgeMeters;
    surfel.chartNormalUnit = unpackOctahedralUnitNormalSnorm16(record.packedChartNormalSnorm16x2);

    const uint geometryWord = record.packedGeometryAndFlags;
    const float radiusFraction = float(geometryWord & 0x3FFu) * (1.0 / 1023.0);
    const float aspectFraction = float((geometryWord >> 10u) & 0xFFu) * (1.0 / 255.0);
    const float azimuthFraction = float((geometryWord >> 18u) & 0xFFu) * (1.0 / 255.0);
    surfel.radiusMeters = lerp(gpuSurfelMinimumRadiusMeters, gpuSurfelMaximumRadiusMeters, radiusFraction);
    surfel.aspectRatio = lerp(gpuSurfelMinimumAspectRatio, gpuSurfelMaximumAspectRatio, aspectFraction);
    surfel.azimuthRadians = azimuthFraction * 6.28318530718;
    surfel.shapeProfileCode = (geometryWord >> 26u) & 3u;
    surfel.ringIndex = (geometryWord >> 28u) & 3u;
    surfel.organicFoliage = ((geometryWord >> 30u) & 1u) != 0u;
    surfel.active = ((geometryWord >> 31u) & 1u) != 0u;

    const uint opticsWord = record.packedOpticsAndCompliance;
    const float3 encodedAlbedo = float3(
        float(opticsWord & 0xFFu), float((opticsWord >> 8u) & 0xFFu), float((opticsWord >> 16u) & 0xFFu)) *
        (1.0 / 255.0);
    surfel.linearAlbedoRgb = encodedAlbedo * encodedAlbedo;
    const float roughnessFraction = float((opticsWord >> 24u) & 0xFu) * (1.0 / 15.0);
    surfel.roughness = lerp(gpuSurfelMinimumRoughness, gpuSurfelMaximumRoughness, roughnessFraction);
    surfel.complianceOrWetness = float((opticsWord >> 28u) & 0xFu) * (1.0 / 15.0);
    return surfel;
}

// Stratified 6-bit bit-reversal + deterministic brick salt produces uniform blue-noise-like prefix thinning.
float computeSurfelStratifiedPrefixRank(uint surfelPoolIndex, int3 brickCoordinate) {
    const uint localIndex = surfelPoolIndex & (gpuSurfelSlotsPerBrick - 1u);
    const uint reversedSixBits =
        ((localIndex & 1u) << 5u) | ((localIndex & 2u) << 3u) | ((localIndex & 4u) << 1u) |
        ((localIndex & 8u) >> 1u) | ((localIndex & 16u) >> 3u) | ((localIndex & 32u) >> 5u);
    const uint brickHash = hashSparseSdfInteger(uint(brickCoordinate.x) * 73856093u ^ uint(brickCoordinate.y) * 19349663u ^
                                                uint(brickCoordinate.z) * 83492791u);
    const uint permutedSlot = reversedSixBits ^ (brickHash & 63u);
    const float subStepJitter = float((brickHash >> 8u) & 0xFFu) * (1.0 / 256.0);
    return (float(permutedSlot) + subStepJitter) * (1.0 / float(gpuSurfelSlotsPerBrick));
}

uint encodeOrderedSortableFloat(float value) {
    const uint rawBits = asuint(value);
    const uint signMask = (rawBits & 0x80000000u) != 0u ? 0xFFFFFFFFu : 0x80000000u;
    return rawBits ^ signMask;
}

float decodeOrderedSortableFloat(uint orderedBits) {
    const uint signMask = (orderedBits & 0x80000000u) != 0u ? 0x80000000u : 0xFFFFFFFFu;
    return asfloat(orderedBits ^ signMask);
}
