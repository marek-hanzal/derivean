// Nanite-style 64-bit atomicMax Compute Software Rasterizer for sub-pixel micro-triangle terrain meshlets
// (Karis, Stubbe & Wihlidal, SIGGRAPH 2021; docs/credits.md). Indirectly dispatched as 1 workgroup (192 threads = 6
// SIMD32 waves) per queued micro-meshlet: Phase A cooperatively decodes & projects only the 81 surface vertices (100%
// coalesced) and derives all 32 radial skirt vertices inline from live outwardUnit; Phase B executes 1 single-pass
// call across all 192 triangles (128 surface in waves 0..3, 64 skirts in waves 4..5) into the linear Software VisBuffer.
#include "gpu-meshlets/GpuMeshletSoftwareRasterizerCore.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer softwareVisibleMeshletIndices : register(t0, space0);
ByteAddressBuffer meshletVertices : register(t1, space0);
ByteAddressBuffer meshletQuantizationBounds : register(t2, space0);
ByteAddressBuffer indirectDispatchCounters : register(t3, space0);
RWStructuredBuffer<uint2> softwareVisibilityBuffer : register(u0, space1);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space2);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space2);
ConstantBuffer<GpuMeshletSoftwareRasterUniforms> rasterUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(2, 2)]] ConstantBuffer<GpuMeshletSoftwareRasterUniforms> rasterUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> softwareVisibleMeshletIndices;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
[[vk::binding(2, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> meshletQuantizationBounds;
[[vk::binding(3, 0)]] StructuredBuffer<uint> indirectDispatchCounters;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint64_t> softwareVisibilityBuffer;
#endif

// Compact 12 B/vertex groupshared layout (1,356 B total): 24.8 subpixel int2 XY + projected depth (< 0 invalid).
groupshared int2 sharedSubpixelPositions[gpuTerrainMeshletTotalVertexCount];
groupshared float sharedProjectedDepths[gpuTerrainMeshletTotalVertexCount];

uint loadSoftwareVisibleMeshletIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return softwareVisibleMeshletIndices.Load(slotIndex * 4u);
#else
    return softwareVisibleMeshletIndices[slotIndex];
#endif
}

GpuTerrainMeshletVertex loadSoftwareRasterVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return meshletVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return meshletVertices[linearVertexIndex];
#endif
}

GpuTerrainMeshletQuantizationBounds loadSoftwareRasterBounds(uint meshletIndex) {
#ifdef DERIVEAN_DXIL
    return meshletQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        meshletIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return meshletQuantizationBounds[meshletIndex];
#endif
}

uint loadSoftwareQueuedMeshletCount(uint wordOffset) {
#ifdef DERIVEAN_DXIL
    return indirectDispatchCounters.Load(wordOffset * 4u);
#else
    return indirectDispatchCounters[wordOffset];
#endif
}

// Analytical zero-memory-load triangle topology matching BuildStaticMeshletIndexTable.hpp bit-for-bit:
// waves 0..3 ([0..127]) = 8x8 CCW upward surface quads; waves 4..5 ([128..191]) = 32 outward clockwise skirt quads.
uint3 resolveStaticTerrainMeshletTriangleIndices(uint triangleIndex) {
    if (triangleIndex < gpuTerrainMeshletSurfaceTriangleCount) {
        const uint quadIndex = triangleIndex >> 1u;
        const uint eastIndex = quadIndex & 7u;
        const uint southIndex = quadIndex >> 3u;
        const uint vertex00 = southIndex * gpuTerrainMeshletGridPointsPerSide + eastIndex;
        const uint vertex10 = vertex00 + 1u;
        const uint vertex01 = vertex00 + gpuTerrainMeshletGridPointsPerSide;
        const uint vertex11 = vertex01 + 1u;
        return (triangleIndex & 1u) == 0u ? uint3(vertex00, vertex01, vertex10) : uint3(vertex10, vertex01, vertex11);
    }
    const uint skirtLocalTriangle = triangleIndex - gpuTerrainMeshletSurfaceTriangleCount;
    const uint skirtIndex = skirtLocalTriangle >> 1u;
    const uint nextSkirtIndex = (skirtIndex + 1u) & 31u;
    const uint topFirst = resolveTerrainMeshletSkirtTopVertex(skirtIndex);
    const uint topSecond = resolveTerrainMeshletSkirtTopVertex(nextSkirtIndex);
    const uint bottomFirst = gpuTerrainMeshletSurfaceVertexCount + skirtIndex;
    const uint bottomSecond = gpuTerrainMeshletSurfaceVertexCount + nextSkirtIndex;
    return (skirtLocalTriangle & 1u) == 0u ? uint3(topFirst, topSecond, bottomFirst)
                                           : uint3(topSecond, bottomSecond, bottomFirst);
}

// Maps any 9x9 perimeter surface grid vertex to its unique clockwise skirt offset [0..31], or 32 for interior vertices.
uint resolveSurfaceVertexPerimeterSkirtOffset(uint surfaceVertexIndex) {
    const uint southIndex = surfaceVertexIndex / gpuTerrainMeshletGridPointsPerSide;
    const uint eastIndex = surfaceVertexIndex - southIndex * gpuTerrainMeshletGridPointsPerSide;
    if (southIndex == 0u && eastIndex < gpuTerrainMeshletQuadsPerSide) {
        return eastIndex;
    }
    if (eastIndex == gpuTerrainMeshletQuadsPerSide && southIndex < gpuTerrainMeshletQuadsPerSide) {
        return gpuTerrainMeshletQuadsPerSide + southIndex;
    }
    if (southIndex == gpuTerrainMeshletQuadsPerSide && eastIndex > 0u) {
        return 2u * gpuTerrainMeshletQuadsPerSide + (gpuTerrainMeshletQuadsPerSide - eastIndex);
    }
    if (eastIndex == 0u && southIndex > 0u) {
        return 3u * gpuTerrainMeshletQuadsPerSide + (gpuTerrainMeshletQuadsPerSide - southIndex);
    }
    return gpuTerrainMeshletSkirtVertexCount;
}

void storeProjectedVertexToShared(uint sharedVertexSlot, float4 clipPosition, float2 subpixelScale,
                                  float2 subpixelBias) {
    if (clipPosition.w > 1.0e-5) {
        const float inverseClipW = 1.0 / clipPosition.w;
        sharedSubpixelPositions[sharedVertexSlot] =
            int2(round(fma(clipPosition.xy * inverseClipW, subpixelScale, subpixelBias)));
        sharedProjectedDepths[sharedVertexSlot] = clipPosition.z * inverseClipW;
    } else {
        sharedSubpixelPositions[sharedVertexSlot] = int2(0, 0);
        sharedProjectedDepths[sharedVertexSlot] = -1.0;
    }
}

[numthreads(192, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint queuedMeshletCount =
        min(loadSoftwareQueuedMeshletCount(rasterUniforms.dispatchAndPassOptions.y),
            rasterUniforms.dispatchAndPassOptions.z);
    if (groupIdentifier.x >= queuedMeshletCount) {
        return;
    }

    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const int viewportMinimumX = int(cameraFrame.targetAndViewportDimensions.z);
    const int viewportMinimumY = int(cameraFrame.targetAndViewportDimensions.w);
    const int viewportMaximumX =
        min(viewportMinimumX + int(cameraFrame.viewportExtentAndReserved.x), int(targetWidthPixels)) - 1;
    const int viewportMaximumY =
        min(viewportMinimumY + int(cameraFrame.viewportExtentAndReserved.y), int(targetHeightPixels)) - 1;
    if (viewportMinimumX > viewportMaximumX || viewportMinimumY > viewportMaximumY) {
        return;
    }

    const uint meshletIndex =
        loadSoftwareVisibleMeshletIndex(rasterUniforms.dispatchAndPassOptions.x + groupIdentifier.x);
    const GpuTerrainMeshletQuantizationBounds bounds = loadSoftwareRasterBounds(meshletIndex);
    const uint linearThread = groupThreadIdentifier.x;
    const float skirtDropMeters = bounds.elevationSpanSkirtAndMetadata.y;

    // Phase A: Coalesced 81-vertex surface decode & projection (waves 0..2); perimeter lanes derive their 32 matching
    // radial skirt vertices inline from live outwardUnit (zero extra vertex loads or spherical projections!).
    if (linearThread < gpuTerrainMeshletSurfaceVertexCount) {
        const float viewportWidthPixels = float(cameraFrame.viewportExtentAndReserved.x);
        const float viewportHeightPixels = float(cameraFrame.viewportExtentAndReserved.y);
        const float2 subpixelScale = float2(viewportWidthPixels * 128.0, -viewportHeightPixels * 128.0);
        const float2 subpixelBias = float2(float(viewportMinimumX) + 0.5 * viewportWidthPixels,
                                           float(viewportMinimumY) + 0.5 * viewportHeightPixels) *
                                    softwareRasterSubpixelScale;

        const uint baseVertexOffset = meshletIndex * gpuTerrainMeshletSurfaceVertexCount;
        const GpuTerrainMeshletVertex vertex = loadSoftwareRasterVertex(baseVertexOffset + linearThread);
        const float3 chartPositionMeters = unpackGpuTerrainMeshletChartPosition(vertex, bounds, false);

        float3 outwardUnit;
        const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
            uniforms, chartPositionMeters.xz, chartPositionMeters.y, outwardUnit);
        const float4 clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
        storeProjectedVertexToShared(linearThread, clipPosition, subpixelScale, subpixelBias);

        const uint skirtOffset = resolveSurfaceVertexPerimeterSkirtOffset(linearThread);
        if (skirtOffset < gpuTerrainMeshletSkirtVertexCount) {
            const float3 skirtEyeRelativeMeters = eyeRelativePointMeters - outwardUnit * skirtDropMeters;
            const float4 skirtClipPosition = mul(uniforms.viewProjection, float4(skirtEyeRelativeMeters, 1.0));
            storeProjectedVertexToShared(gpuTerrainMeshletSurfaceVertexCount + skirtOffset, skirtClipPosition,
                                         subpixelScale, subpixelBias);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Phase B: Single-pass 192-lane rasterization (waves 0..3 = 128 surface tris; waves 4..5 = 64 skirt tris).
    if (linearThread >= gpuTerrainMeshletSurfaceTriangleCount && skirtDropMeters <= 0.0) {
        return;
    }
    const uint3 localIndices = resolveStaticTerrainMeshletTriangleIndices(linearThread);
    const float depth0 = sharedProjectedDepths[localIndices.x];
    const float depth1 = sharedProjectedDepths[localIndices.y];
    const float depth2 = sharedProjectedDepths[localIndices.z];
    if (depth0 < 0.0 || depth1 < 0.0 || depth2 < 0.0) {
        return;
    }

    const int2 subpixel0 = sharedSubpixelPositions[localIndices.x];
    const int2 subpixel1 = sharedSubpixelPositions[localIndices.y];
    const int2 subpixel2 = sharedSubpixelPositions[localIndices.z];
    const int2 minimumSubpixel = min(subpixel0, min(subpixel1, subpixel2));
    const int2 maximumSubpixel = max(subpixel0, max(subpixel1, subpixel2));
    const int minimumPixelX = max((minimumSubpixel.x + 127) >> 8, viewportMinimumX);
    const int maximumPixelX = min((maximumSubpixel.x - 128) >> 8, viewportMaximumX);
    const int minimumPixelY = max((minimumSubpixel.y + 127) >> 8, viewportMinimumY);
    const int maximumPixelY = min((maximumSubpixel.y - 128) >> 8, viewportMaximumY);
    if (minimumPixelX > maximumPixelX || minimumPixelY > maximumPixelY) {
        return;
    }

    rasterizeSoftwareTriangleShiftedFloat(softwareVisibilityBuffer, subpixel0, subpixel1, subpixel2, depth0, depth1,
                                          depth2, minimumPixelX, maximumPixelX, minimumPixelY, maximumPixelY,
                                          targetWidthPixels, meshletIndex, linearThread,
                                          rasterUniforms.dispatchAndPassOptions.w);
}
