// Shared GPU-Driven Fluid Meshlet schemas and 15-ring concentric slot mapping (0.5 m .. 524 km).
#pragma once

#include "gpu-meshlets/GpuTerrainMeshletShared.slang"

static const uint gpuFluidMeshletRingGridSide = 16u;
static const uint gpuFluidMeshletInnerHoleSide = 8u;
static const uint gpuFluidMeshletRingZeroCount = 256u;
static const uint gpuFluidMeshletOuterRingCount = 192u;
static const uint gpuFluidMeshletRingCount = 15u;
static const uint gpuFluidMeshletTotalCount = 2944u;

static const uint gpuFluidKindEmpty = 0u;
static const uint gpuFluidKindTranslucent = 1u;
static const uint gpuFluidKindOpaque = 2u;

// Matches C++ GpuFluidMeshletVertex (80 bytes = 5 x float4, layout-compatible with GpuFluidCommon.slang).
struct GpuFluidMeshletVertex {
    float4 chartPositionAndDepthMeters;
    float4 chartNormalAndTemperatureKelvin;
    float4 meltIcePresenceAndVelocity;
    float4 opticalAbsorptionAndCrustSkin;
    float4 oceanWaveStateAndDirectionChart;
};

// Matches C++ GpuFluidMeshletDescriptor (48 bytes = 3 x float4).
struct GpuFluidMeshletDescriptor {
    float4 projectedBoundingSphere;
    float4 chartOriginEdgeAndRing;
    uint4 fluidKindAndFlags;
};

// Matches C++ GpuFluidMeshletBuildUniforms (512 bytes = 32 x 16B std140).
struct GpuFluidMeshletBuildUniforms {
    GpuTerrainMeshletRingConfiguration rings[15];
    uint4 dirtyRingMaskAndCounts;
    float4 planetRadiusAndReserved;
};

// Matches C++ GpuFluidMeshletCullUniforms (304 bytes = 19 x 16B std140).
struct GpuFluidMeshletCullUniforms {
    float4x4 cullViewProjection;
    float4x4 hiZViewProjection;
    float4 frustumPlanes[6];
    float4 eyeProjectedMetersAndRadius;
    uint4 hiZDimensionsAndTargetKind;
    uint4 bufferOffsetsAndCounts;
    float4 hiZViewportOriginAndScaleNormalized;
    float4 hiZNearFarAndOptions;
};

// Matches C++ GpuFluidIndirectDrawUniforms (16 bytes, std140).
struct GpuFluidIndirectDrawUniforms {
    uint4 visibleBaseOffsetAndReserved;
};

void decodeFluidMeshletRingSlot(uint meshletIndex, GpuFluidMeshletBuildUniforms buildUniforms,
                                out uint ringIndexOut, out uint localMeshletXOut, out uint localMeshletZOut) {
    const uint slotInRing =
        meshletIndex < gpuFluidMeshletRingZeroCount
            ? meshletIndex
            : ((meshletIndex - gpuFluidMeshletRingZeroCount) % gpuFluidMeshletOuterRingCount);
    ringIndexOut = meshletIndex < gpuFluidMeshletRingZeroCount
                       ? 0u
                       : (1u + ((meshletIndex - gpuFluidMeshletRingZeroCount) / gpuFluidMeshletOuterRingCount));
    const uint4 holeBounds = buildUniforms.rings[min(ringIndexOut, gpuFluidMeshletRingCount - 1u)].holeBoundsMeshlets;
    decodeConcentricRingMeshletCoordinate(ringIndexOut, slotInRing, gpuFluidMeshletRingGridSide,
                                          gpuFluidMeshletInnerHoleSide, holeBounds, localMeshletXOut,
                                          localMeshletZOut);
}
