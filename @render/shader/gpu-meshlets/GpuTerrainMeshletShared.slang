// Shared GPU-Driven Terrain Meshlet structs, constants, ring-slot bijection, and Karis et al. (SIGGRAPH 2021, Nanite)
// 8-byte quantized vertex packing/unpacking with Cigolle et al. (JCGT 2014) snorm8x2 octahedral normals matching
// @render/src/gpu-meshlets/{constant/GpuTerrainMeshletConstants,schema/*,fn/QuantizeGpuTerrainMeshletVertex}.hpp.
// Strictly <= 250 lines with zero abbreviations (docs/credits.md).
#pragma once

#include "world/OctahedralNormalEncoding.slang"

static const uint gpuTerrainMeshletQuadsPerSide = 8u;
static const uint gpuTerrainMeshletGridPointsPerSide = 9u;
static const uint gpuTerrainMeshletSurfaceVertexCount = 81u;
static const uint gpuTerrainMeshletSkirtVertexCount = 32u;
static const uint gpuTerrainMeshletTotalVertexCount = 113u;
static const uint gpuTerrainMeshletSurfaceTriangleCount = 128u;
static const uint gpuTerrainMeshletSkirtTriangleCount = 64u;
static const uint gpuTerrainMeshletTotalTriangleCount = 192u;
static const uint gpuTerrainMeshletSurfaceIndexCount = 384u;
static const uint gpuTerrainMeshletTotalIndexCount = 576u;
static const uint gpuTerrainMeshletVertexByteStride = 8u;
static const uint gpuTerrainMeshletQuantizationBoundsByteStride = 32u;
static const uint gpuTerrainMeshletDescriptorByteStride = 48u;

static const float gpuTerrainMeshletMinimumElevationSpanMeters = 1.0e-3;
static const float gpuTerrainMeshletQuantizationScale = 65535.0;
static const float gpuTerrainMeshletInverseQuantizationScale = 1.0 / 65535.0;

static const uint gpuTerrainMeshletRingGridSide = 32u;
static const uint gpuTerrainMeshletInnerHoleSide = 16u;
static const uint gpuTerrainMeshletRingZeroCount = 1024u;
static const uint gpuTerrainMeshletOuterRingCount = 768u;
static const uint gpuTerrainMeshletRingCount = 14u;
static const uint gpuTerrainMeshletTotalCount = 11008u;

static const uint gpuTerrainCullModeFrustumOnly = 0u;
static const uint gpuTerrainCullModeCameraPassOnePreviousHiZ = 1u;
static const uint gpuTerrainCullModeCameraPassTwoCurrentHiZ = 2u;

static const uint gpuTerrainDescriptorFlagActive = 1u;
static const uint gpuTerrainDescriptorFlagOuterWest = 2u;
static const uint gpuTerrainDescriptorFlagOuterEast = 4u;
static const uint gpuTerrainDescriptorFlagOuterNorth = 8u;
static const uint gpuTerrainDescriptorFlagOuterSouth = 16u;
static const uint gpuTerrainDescriptorFlagHasMoltenPlate = 32u;

// Matches C++ GpuTerrainMeshletVertex (8 bytes, uint2; 4x smaller than 32 B):
// packedChartEastAndSouth: low 16 bits = uint16 quantizedEast [0..65535], high 16 bits = uint16 quantizedSouth [0..65535].
// packedElevationAndNormal: low 16 bits = uint16 quantizedElevation [0..65535], high 16 bits = snorm8x2 octahedral normal.
struct GpuTerrainMeshletVertex {
    uint packedChartEastAndSouth;
    uint packedElevationAndNormal;
};

// Matches C++ GpuTerrainMeshletQuantizationBounds (32 bytes, 2 x 16B std140/std430).
struct GpuTerrainMeshletQuantizationBounds {
    // x = originWestMeters, y = minimumElevationMeters, z = originNorthMeters, w = horizontalEdgeMeters.
    float4 originAndHorizontalEdgeMeters;
    // x = elevationSpanMeters (> 0), y = skirtDropMeters (>= 0), z = patchLevelOrRingIndex, w = reserved.
    float4 elevationSpanSkirtAndMetadata;
};

// Matches C++ GpuTerrainMeshletDescriptor (48 bytes, 3 x 16B std140; -25% bandwidth vs 64B).
struct GpuTerrainMeshletDescriptor {
    float4 projectedBoundingSphere;
    float4 chartOriginEdgeAndRing;
    // x = snorm16x2 octahedral backface cone axis, y = asuint(coneCutoffSinAngle),
    // z = f16x2(minimumElevationMeters, maximumElevationMeters), w = descriptorFlags.
    uint4 packedConeElevationAndFlags;
};

// Matches C++ GpuTerrainMeshletRingConfiguration (32 bytes, 2 x 16B std140).
struct GpuTerrainMeshletRingConfiguration {
    float4 originChartEdgeAndFirstMeshlet;
    uint4 holeBoundsMeshlets;
};

// Matches C++ GpuTerrainMeshletBuildUniforms (480 bytes, 30 x 16B std140).
struct GpuTerrainMeshletBuildUniforms {
    GpuTerrainMeshletRingConfiguration rings[14];
    uint4 dirtyRingMaskAndCounts;
    float4 planetRadiusAndReserved;
};

// Matches C++ GpuTerrainMeshletCullUniforms (352 bytes, 22 x 16B std140).
struct GpuTerrainMeshletCullUniforms {
    float4x4 cullViewProjection;
    float4x4 hiZViewProjection;
    float4 frustumPlanes[6];
    float4 eyeProjectedMetersAndRadius;
    float4 hiZEyeDeltaAndBandACutout;
    float4 observerChartAndReserved;
    uint4 hiZDimensionsAndMode;
    uint4 bufferOffsetsAndCounts;
    float4 hiZViewportOriginAndScaleNormalized;
    float4 hiZNearFarAndOptions;
    uint4 renderViewportOriginAndExtentPixels;
};

// Matches C++ GpuTerrainMeshletDrawUniforms (32 bytes, 2 x 16B std140).
struct GpuTerrainMeshletDrawUniforms {
    uint4 drawOffsetsAndFlags;
    float4 observerChartAndBandACutout;
};

// Matches C++ ResetGpuIndirectUniforms (16 bytes, std140).
struct ResetGpuIndirectUniforms {
    uint4 countsAndIndices;
};

// Maps clockwise perimeter skirt vertex offset [0..31] to its matching top border grid vertex [0..80].
uint resolveTerrainMeshletSkirtTopVertex(uint skirtOffset) {
    if (skirtOffset < gpuTerrainMeshletQuadsPerSide) {
        return skirtOffset;
    }
    if (skirtOffset < 2u * gpuTerrainMeshletQuadsPerSide) {
        return (skirtOffset - gpuTerrainMeshletQuadsPerSide) * gpuTerrainMeshletGridPointsPerSide +
               gpuTerrainMeshletQuadsPerSide;
    }
    if (skirtOffset < 3u * gpuTerrainMeshletQuadsPerSide) {
        return gpuTerrainMeshletQuadsPerSide * gpuTerrainMeshletGridPointsPerSide +
               (gpuTerrainMeshletQuadsPerSide - (skirtOffset - 2u * gpuTerrainMeshletQuadsPerSide));
    }
    return (gpuTerrainMeshletQuadsPerSide - (skirtOffset - 3u * gpuTerrainMeshletQuadsPerSide)) *
           gpuTerrainMeshletGridPointsPerSide;
}

// Resolves a local index [0..112] into its stored surface vertex slot [0..80] plus a skirt-drop indicator.
uint resolveTerrainMeshletStorageVertexSlot(uint localVertexIndex, out bool isSkirtVertexOut) {
    if (localVertexIndex >= gpuTerrainMeshletSurfaceVertexCount) {
        isSkirtVertexOut = true;
        return resolveTerrainMeshletSkirtTopVertex(localVertexIndex - gpuTerrainMeshletSurfaceVertexCount);
    }
    isSkirtVertexOut = false;
    return localVertexIndex;
}

GpuTerrainMeshletQuantizationBounds buildGpuTerrainMeshletQuantizationBounds(
    float originWestMeters, float originNorthMeters, float horizontalEdgeMeters, float minimumSurfaceElevationMeters,
    float maximumSurfaceElevationMeters, float skirtDropMeters, uint patchLevelOrRingIndex
) {
    const float safeEdgeMeters = max(horizontalEdgeMeters, 1.0e-3);
    const float safeElevationSpanMeters =
        max(maximumSurfaceElevationMeters - minimumSurfaceElevationMeters, gpuTerrainMeshletMinimumElevationSpanMeters);
    GpuTerrainMeshletQuantizationBounds bounds;
    bounds.originAndHorizontalEdgeMeters =
        float4(originWestMeters, minimumSurfaceElevationMeters, originNorthMeters, safeEdgeMeters);
    bounds.elevationSpanSkirtAndMetadata =
        float4(safeElevationSpanMeters, max(skirtDropMeters, 0.0), float(patchLevelOrRingIndex), 0.0);
    return bounds;
}

uint quantizeNormalizedCoordinateToUint16(float normalizedCoordinate) {
    const float clampedNormalized = saturate(isfinite(normalizedCoordinate) ? normalizedCoordinate : 0.0);
    return min(uint(round(clampedNormalized * gpuTerrainMeshletQuantizationScale)), 65535u);
}

GpuTerrainMeshletVertex packGpuTerrainMeshletVertexNormalized(
    float normalizedEast, float normalizedSouth, float elevationMeters, float3 chartNormalUnit,
    GpuTerrainMeshletQuantizationBounds bounds
) {
    const uint quantizedEast = quantizeNormalizedCoordinateToUint16(normalizedEast);
    const uint quantizedSouth = quantizeNormalizedCoordinateToUint16(normalizedSouth);
    const float safeElevationSpan =
        max(bounds.elevationSpanSkirtAndMetadata.x, gpuTerrainMeshletMinimumElevationSpanMeters);
    const float normalizedElevation =
        (elevationMeters - bounds.originAndHorizontalEdgeMeters.y) / safeElevationSpan;
    const uint quantizedElevation = quantizeNormalizedCoordinateToUint16(normalizedElevation);
    const uint packedNormalSnorm8x2 = packOctahedralNormalSnorm8x2(chartNormalUnit);

    GpuTerrainMeshletVertex vertex;
    vertex.packedChartEastAndSouth = (quantizedEast & 0xFFFFu) | ((quantizedSouth & 0xFFFFu) << 16u);
    vertex.packedElevationAndNormal = (quantizedElevation & 0xFFFFu) | ((packedNormalSnorm8x2 & 0xFFFFu) << 16u);
    return vertex;
}

float3 unpackGpuTerrainMeshletChartPosition(GpuTerrainMeshletVertex vertex, GpuTerrainMeshletQuantizationBounds bounds,
                                            bool isSkirtVertex) {
    const float normalizedEast =
        float(vertex.packedChartEastAndSouth & 0xFFFFu) * gpuTerrainMeshletInverseQuantizationScale;
    const float normalizedSouth =
        float((vertex.packedChartEastAndSouth >> 16u) & 0xFFFFu) * gpuTerrainMeshletInverseQuantizationScale;
    const float normalizedElevation =
        float(vertex.packedElevationAndNormal & 0xFFFFu) * gpuTerrainMeshletInverseQuantizationScale;
    const float eastMeters =
        bounds.originAndHorizontalEdgeMeters.x + normalizedEast * bounds.originAndHorizontalEdgeMeters.w;
    const float southMeters =
        bounds.originAndHorizontalEdgeMeters.z + normalizedSouth * bounds.originAndHorizontalEdgeMeters.w;
    const float surfaceElevationMeters =
        bounds.originAndHorizontalEdgeMeters.y + normalizedElevation * bounds.elevationSpanSkirtAndMetadata.x;
    const float elevationMeters =
        isSkirtVertex ? (surfaceElevationMeters - bounds.elevationSpanSkirtAndMetadata.y) : surfaceElevationMeters;
    return float3(eastMeters, elevationMeters, southMeters);
}

float3 unpackGpuTerrainMeshletChartNormal(GpuTerrainMeshletVertex vertex) {
    return unpackOctahedralNormalSnorm8x2((vertex.packedElevationAndNormal >> 16u) & 0xFFFFu);
}

// Shared concentric hollow-ring slot decoder reused across Band B/C Terrain Meshlets and GPU Fluid Meshlets.
void decodeConcentricRingMeshletCoordinate(uint ringIndex, uint slotInRing, uint ringGridSide, uint innerHoleSide,
                                           uint4 holeBounds, out uint localMeshletXOut, out uint localMeshletZOut) {
    if (ringIndex == 0u) {
        localMeshletXOut = slotInRing % ringGridSide;
        localMeshletZOut = slotInRing / ringGridSide;
        return;
    }
    const uint holeMinimumX = holeBounds.x;
    const uint holeMinimumZ = holeBounds.y;
    const uint holeMaximumZ = holeBounds.w;
    const uint topBandCount = holeMinimumZ * ringGridSide;
    const uint middleRowCount = ringGridSide - innerHoleSide;
    const uint middleBandCount = innerHoleSide * middleRowCount;
    if (slotInRing < topBandCount) {
        localMeshletZOut = slotInRing / ringGridSide;
        localMeshletXOut = slotInRing % ringGridSide;
    } else if (slotInRing < topBandCount + middleBandCount) {
        const uint middleSlot = slotInRing - topBandCount;
        localMeshletZOut = holeMinimumZ + (middleSlot / middleRowCount);
        const uint columnIndex = middleSlot % middleRowCount;
        localMeshletXOut = columnIndex < holeMinimumX ? columnIndex : (columnIndex + innerHoleSide);
    } else {
        const uint bottomSlot = slotInRing - (topBandCount + middleBandCount);
        localMeshletZOut = holeMaximumZ + (bottomSlot / ringGridSide);
        localMeshletXOut = bottomSlot % ringGridSide;
    }
}

// Maps flat meshletIndex [0..11007] to (ringIndex, localMeshletX, localMeshletZ) in O(1).
void decodeTerrainMeshletRingSlot(uint meshletIndex, GpuTerrainMeshletBuildUniforms buildUniforms,
                                  out uint ringIndexOut, out uint localMeshletXOut, out uint localMeshletZOut) {
    const uint slotInRing =
        meshletIndex < gpuTerrainMeshletRingZeroCount
            ? meshletIndex
            : ((meshletIndex - gpuTerrainMeshletRingZeroCount) % gpuTerrainMeshletOuterRingCount);
    ringIndexOut = meshletIndex < gpuTerrainMeshletRingZeroCount
                       ? 0u
                       : (1u + ((meshletIndex - gpuTerrainMeshletRingZeroCount) / gpuTerrainMeshletOuterRingCount));
    const uint4 holeBounds = buildUniforms.rings[min(ringIndexOut, gpuTerrainMeshletRingCount - 1u)].holeBoundsMeshlets;
    decodeConcentricRingMeshletCoordinate(ringIndexOut, slotInRing, gpuTerrainMeshletRingGridSide,
                                          gpuTerrainMeshletInnerHoleSide, holeBounds, localMeshletXOut,
                                          localMeshletZOut);
}
