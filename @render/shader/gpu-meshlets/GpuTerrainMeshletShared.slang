// Shared GPU-Driven Band B/C Terrain Meshlet structs, constants, ring-slot bijection, and Strugar (2009) CDLOD
// continuous vertex geomorphing matching @render/src/gpu-meshlets/{constant/GpuTerrainMeshletConstants,schema/*}.hpp.
// Reference: Filip Strugar (2009), "Continuous Distance-Dependent Level of Detail for Rendering Heightmaps",
// Journal of Graphics, GPU, and Game Tools 14(4), 57-74. Strictly <= 250 lines.
#pragma once

#include "world/OctahedralNormalEncoding.slang"

static const uint gpuTerrainMeshletQuadsPerSide = 8u;
static const uint gpuTerrainMeshletGridPointsPerSide = 9u;
static const uint gpuTerrainMeshletSurfaceVertexCount = 81u;
static const uint gpuTerrainMeshletSkirtVertexCount = 32u;
static const uint gpuTerrainMeshletTotalVertexCount = 113u;
static const uint gpuTerrainMeshletTotalTriangleCount = 192u;
static const uint gpuTerrainMeshletSurfaceIndexCount = 384u;
static const uint gpuTerrainMeshletTotalIndexCount = 576u;
static const uint gpuTerrainMeshletVertexByteStride = 32u;
static const uint gpuTerrainMeshletDescriptorByteStride = 48u;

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

// Matches C++ GpuTerrainMeshletVertex (32 bytes, 2 x 16B std140; -33.3% VRAM/bandwidth vs 48B).
struct GpuTerrainMeshletVertex {
    float4 chartPositionAndSkirt;
    // x = snorm16x2 octahedral chartUnitNormal, y = asuint(coarseElevationDeltaMeters),
    // z = f16(slopeGradient) | (unorm16(morphStartRatio) << 16), w = ringIndexOrPatchLevel.
    uint4 packedNormalAndMorph;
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

// Matches C++ GpuTerrainMeshletCullUniforms (336 bytes, 21 x 16B std140).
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

// Relief-importance CDLOD morph start modulation (Strugar 2009): flat plains and open ocean morph earlier (0.65x ring
// extent, strictly above the 0.625x maximum snapped inner-hole edge distance) to suppress geometric shimmer, while
// steep high-relief mountain silhouettes retain crisp fine vertices up to 0.76x ring extent before morphing smoothly
// into Ring r+1 by 0.85x (strictly below the 0.875x minimum snapped outer-border distance -> mathematically crack-free
// on both inner and outer ring borders!). Strictly vertex-local so adjacent meshlets agree bit-for-bit on shared edges.
float computeTerrainMeshletCdlodMorphStartMeters(float ringHalfExtentMeters, float coarseElevationDeltaMeters,
                                                 float slopeGradient, float vertexSpacingMeters) {
    const float normalizedDelta = abs(coarseElevationDeltaMeters) / max(vertexSpacingMeters * 0.14, 0.35);
    const float reliefImportance =
        saturate(max(smoothstep(0.08, 0.85, normalizedDelta), smoothstep(0.14, 0.55, slopeGradient)));
    return ringHalfExtentMeters * lerp(0.65, 0.76, reliefImportance);
}

// Canonical Chebyshev L_inf CDLOD morph factor in [0.0, 1.0] matching concentric square meshlet rings.
float computeTerrainMeshletCdlodMorphFactor(float2 vertexChartEastSouthMeters, float2 observerChartEastSouthMeters,
                                            float morphStartMeters, float morphEndMeters) {
    const float2 deltaMeters = abs(vertexChartEastSouthMeters - observerChartEastSouthMeters);
    const float chebyshevDistanceMeters = max(deltaMeters.x, deltaMeters.y);
    const float safeSpan = max(morphEndMeters - morphStartMeters, 1.0e-3);
    const float linearFactor = saturate((chebyshevDistanceMeters - morphStartMeters) / safeSpan);
    return linearFactor * linearFactor * (3.0 - 2.0 * linearFactor);
}

GpuTerrainMeshletVertex packGpuTerrainMeshletVertex(
    float4 chartPositionAndSkirt, float3 chartNormalUnit, float slopeGradient, float coarseElevationDeltaMeters,
    float morphStartMeters, float ringMorphEndMeters, uint ringIndexOrPatchLevel
) {
    const uint halfSlopeWord = f32tof16(clamp(slopeGradient, 0.0, maximumSafeHalfFloatRadiance)) & 0xFFFFu;
    const float morphStartRatio = saturate(morphStartMeters / max(ringMorphEndMeters, 1.0e-3));
    const uint quantizedMorphStartRatio = uint(round(morphStartRatio * 65535.0)) & 0xFFFFu;
    GpuTerrainMeshletVertex vertex;
    vertex.chartPositionAndSkirt = chartPositionAndSkirt;
    vertex.packedNormalAndMorph = uint4(
        packOctahedralNormalSnorm16x2(chartNormalUnit),
        asuint(coarseElevationDeltaMeters),
        halfSlopeWord | (quantizedMorphStartRatio << 16u),
        ringIndexOrPatchLevel);
    return vertex;
}

float3 unpackGpuTerrainMeshletChartNormal(GpuTerrainMeshletVertex vertex) {
    return unpackOctahedralNormalSnorm16x2(vertex.packedNormalAndMorph.x);
}

// Shared Strugar (2009) CDLOD vertical geomorphing called identically by Visibility Vertex and
// ResolveGpuMeshletVisibility analytical ray-triangle intersection (bit-for-bit triangle parity!).
GpuTerrainMeshletVertex applyTerrainMeshletCdlodGeomorphing(GpuTerrainMeshletVertex vertex,
                                                            float2 observerChartEastSouthMeters) {
    const float coarseElevationDeltaMeters = asfloat(vertex.packedNormalAndMorph.y);
    if (abs(coarseElevationDeltaMeters) <= 1.0e-5) {
        return vertex;
    }
    const uint ringIndex = vertex.packedNormalAndMorph.w;
    const float ringMorphEndMeters = (ringIndex == 0u) ? 148.5 : (float(160u << min(ringIndex, 15u)) * 0.85);
    const float morphStartRatio = float((vertex.packedNormalAndMorph.z >> 16u) & 0xFFFFu) * (1.0 / 65535.0);
    const float morphStartMeters = morphStartRatio * ringMorphEndMeters;
    const float morphFactor = computeTerrainMeshletCdlodMorphFactor(
        vertex.chartPositionAndSkirt.xz, observerChartEastSouthMeters, morphStartMeters, ringMorphEndMeters);
    vertex.chartPositionAndSkirt.y += coarseElevationDeltaMeters * morphFactor;
    return vertex;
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
