// Shared GPU-Driven Band B/C Terrain Meshlet structs, constants, and ring-slot bijection matching
// @render/src/gpu-meshlets/{constant/GpuTerrainMeshletConstants,schema/*}.hpp byte-for-byte.
#pragma once

static const uint gpuTerrainMeshletQuadsPerSide = 8u;
static const uint gpuTerrainMeshletGridPointsPerSide = 9u;
static const uint gpuTerrainMeshletSurfaceVertexCount = 81u;
static const uint gpuTerrainMeshletSkirtVertexCount = 32u;
static const uint gpuTerrainMeshletTotalVertexCount = 113u;
static const uint gpuTerrainMeshletTotalTriangleCount = 192u;
static const uint gpuTerrainMeshletSurfaceIndexCount = 384u;
static const uint gpuTerrainMeshletTotalIndexCount = 576u;

static const uint gpuTerrainMeshletRingGridSide = 32u;
static const uint gpuTerrainMeshletInnerHoleSide = 16u;
static const uint gpuTerrainMeshletRingZeroCount = 1024u;
static const uint gpuTerrainMeshletOuterRingCount = 768u;
static const uint gpuTerrainMeshletRingCount = 13u;
static const uint gpuTerrainMeshletTotalCount = 10240u;

static const uint gpuTerrainCullModeFrustumOnly = 0u;
static const uint gpuTerrainCullModeCameraPassOnePreviousHiZ = 1u;
static const uint gpuTerrainCullModeCameraPassTwoCurrentHiZ = 2u;
static const uint gpuTerrainCullModeShadowCascade = 3u;

static const uint gpuTerrainDescriptorFlagActive = 1u;
static const uint gpuTerrainDescriptorFlagOuterWest = 2u;
static const uint gpuTerrainDescriptorFlagOuterEast = 4u;
static const uint gpuTerrainDescriptorFlagOuterNorth = 8u;
static const uint gpuTerrainDescriptorFlagOuterSouth = 16u;
static const uint gpuTerrainDescriptorFlagHasMoltenPlate = 32u;

// Matches C++ GpuTerrainMeshletVertex (32 bytes, 2 x 16B std140).
struct GpuTerrainMeshletVertex {
    float4 chartPositionAndSkirt;
    float4 chartNormalAndSlope;
};

// Matches C++ GpuTerrainMeshletDescriptor (64 bytes, 4 x 16B std140).
struct GpuTerrainMeshletDescriptor {
    float4 projectedBoundingSphere;
    float4 backfaceNormalCone;
    float4 chartOriginEdgeAndRing;
    float4 elevationBoundsAndFlags;
};

// Matches C++ GpuTerrainMeshletRingConfiguration (32 bytes, 2 x 16B std140).
struct GpuTerrainMeshletRingConfiguration {
    float4 originChartEdgeAndFirstMeshlet;
    uint4 holeBoundsMeshlets;
};

// Matches C++ GpuTerrainMeshletBuildUniforms (448 bytes, 28 x 16B std140).
struct GpuTerrainMeshletBuildUniforms {
    GpuTerrainMeshletRingConfiguration rings[13];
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
    float4 observerChartAndShadowFlag;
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

// Maps flat meshletIndex [0..10239] to (ringIndex, localMeshletX, localMeshletZ) in O(1).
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
