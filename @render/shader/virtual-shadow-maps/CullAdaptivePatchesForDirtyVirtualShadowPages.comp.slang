// Pass 4 of Virtual Shadow Maps: indirectly dispatched with (renderedDirtyPageCount, 1, 1) workgroups (0 workgroups
// on steady cached frames!). Each workgroup culls AdaptiveTerrainRenderer's unified GPU quadtree leaf patches against
// one dirty 128x128 virtual page's light-space XY bounding box and appends compact (leafPatchIndex, dirtyPageJobIndex)
// pairs for a single indirect depth draw pass.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer dirtyPageWorkList : register(t0, space0);
ByteAddressBuffer patchVertices : register(t1, space0);
ByteAddressBuffer patchQuantizationBounds : register(t2, space0);
ByteAddressBuffer quadtreeCounters : register(t3, space0);
RWStructuredBuffer<VirtualShadowPatchPageDrawPair> patchPageDrawPairs : register(u0, space1);
RWStructuredBuffer<uint> indirectDrawAndCounters : register(u1, space1);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<VirtualShadowDirtyPageJob> dirtyPageWorkList;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
[[vk::binding(2, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds;
[[vk::binding(3, 0)]] StructuredBuffer<uint> quadtreeCounters;
[[vk::binding(0, 1)]] RWStructuredBuffer<VirtualShadowPatchPageDrawPair> patchPageDrawPairs;
[[vk::binding(1, 1)]] RWStructuredBuffer<uint> indirectDrawAndCounters;
#endif

VirtualShadowDirtyPageJob loadDirtyPageJob(uint jobIndex) {
#ifdef DERIVEAN_DXIL
    return dirtyPageWorkList.Load<VirtualShadowDirtyPageJob>(jobIndex * 48u);
#else
    return dirtyPageWorkList[jobIndex];
#endif
}

GpuTerrainMeshletVertex loadCullPatchVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return patchVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return patchVertices[linearVertexIndex];
#endif
}

GpuTerrainMeshletQuantizationBounds loadCullPatchQuantizationBounds(uint leafIndex) {
#ifdef DERIVEAN_DXIL
    return patchQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        leafIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return patchQuantizationBounds[leafIndex];
#endif
}

uint loadCullQuadtreeLeafCount() {
#ifdef DERIVEAN_DXIL
    return quadtreeCounters.Load(4u);
#else
    return quadtreeCounters[1u];
#endif
}

float3 projectPatchVertexToLightSpace(uint baseVertexOffset, uint localVertexSlot,
                                      GpuTerrainMeshletQuantizationBounds bounds, float planetRadiusMeters) {
    const GpuTerrainMeshletVertex vertex = loadCullPatchVertex(baseVertexOffset + localVertexSlot);
    const float3 chartPositionMeters = unpackGpuTerrainMeshletChartPosition(vertex, bounds, false);
    float3 unusedOutwardUnit;
    const float3 anchorPointMeters = projectPlanetChartPointToAnchorMeters(
        planetRadiusMeters, chartPositionMeters.xz, chartPositionMeters.y, unusedOutwardUnit);
    return projectAnchorPointToVirtualShadowLightSpace(virtualShadowUniforms, anchorPointMeters);
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint dirtyPageJobIndex = groupIdentifier.x;
    const uint renderedDirtyPageCount = indirectDrawAndCounters[virtualShadowCounterRenderedDirtyWord];
    if (dirtyPageJobIndex >= renderedDirtyPageCount) {
        return;
    }

    const VirtualShadowDirtyPageJob job = loadDirtyPageJob(dirtyPageJobIndex);
    const float2 pageMinimumLightPlane = job.pageLightOriginAndSizeMeters.xy;
    const float2 pageMaximumLightPlane =
        pageMinimumLightPlane + float2(job.pageLightOriginAndSizeMeters.z, job.pageLightOriginAndSizeMeters.z);
    const float maximumLightDepthMeters =
        job.depthRangeAndTilePixelOrigin.x + (1.0 / max(job.depthRangeAndTilePixelOrigin.y, 1.0e-7));
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const uint activeLeafCount = min(loadCullQuadtreeLeafCount(), adaptiveTerrainMaximumLeafPatches);

    for (uint leafIndex = groupThreadIdentifier.x; leafIndex < activeLeafCount; leafIndex += 256u) {
        const GpuTerrainMeshletQuantizationBounds bounds = loadCullPatchQuantizationBounds(leafIndex);
        const float patchEdgeMeters = bounds.originAndHorizontalEdgeMeters.w;
        const uint baseVertexOffset = leafIndex * gpuTerrainMeshletSurfaceVertexCount;

        // Sample 4 corners + center vertex (already synthesized in patchVertices) to build a tight conservative
        // light-space XY AABB accounting for steep relief spikes, perimeter skirts, and planetary sagitta.
        const float3 corner00 = projectPatchVertexToLightSpace(baseVertexOffset, 0u, bounds, planetRadiusMeters);
        const float3 corner10 = projectPatchVertexToLightSpace(baseVertexOffset, 8u, bounds, planetRadiusMeters);
        const float3 centerPoint = projectPatchVertexToLightSpace(baseVertexOffset, 40u, bounds, planetRadiusMeters);
        const float3 corner01 = projectPatchVertexToLightSpace(baseVertexOffset, 72u, bounds, planetRadiusMeters);
        const float3 corner11 = projectPatchVertexToLightSpace(baseVertexOffset, 80u, bounds, planetRadiusMeters);

        float2 minimumLightPlane = min(min(corner00.xy, corner10.xy), min(corner01.xy, corner11.xy));
        float2 maximumLightPlane = max(max(corner00.xy, corner10.xy), max(corner01.xy, corner11.xy));
        minimumLightPlane = min(minimumLightPlane, centerPoint.xy);
        maximumLightPlane = max(maximumLightPlane, centerPoint.xy);

        const float minimumDepth =
            min(centerPoint.z, min(min(corner00.z, corner10.z), min(corner01.z, corner11.z)));
        const float skirtPaddingMeters = clamp(patchEdgeMeters * 0.08, 0.25, 180.0);
        const float curvatureSagittaMeters = (patchEdgeMeters * patchEdgeMeters) / max(8.0 * planetRadiusMeters, 1.0);
        const float conservativePaddingMeters =
            max(patchEdgeMeters * 0.22, skirtPaddingMeters + curvatureSagittaMeters + 6.0);

        minimumLightPlane -= float2(conservativePaddingMeters, conservativePaddingMeters);
        maximumLightPlane += float2(conservativePaddingMeters, conservativePaddingMeters);

        if (maximumLightPlane.x < pageMinimumLightPlane.x || minimumLightPlane.x > pageMaximumLightPlane.x ||
            maximumLightPlane.y < pageMinimumLightPlane.y || minimumLightPlane.y > pageMaximumLightPlane.y) {
            continue;
        }
        // Only cull patches strictly behind the far depth bound; casters in front of near clamp to 0.0 and still shadow.
        if (minimumDepth - conservativePaddingMeters > maximumLightDepthMeters) {
            continue;
        }

        uint pairWriteIndex = 0u;
        InterlockedAdd(indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 1u], 1u, pairWriteIndex);
        if (pairWriteIndex < virtualShadowMaximumPatchPageDrawPairs) {
            VirtualShadowPatchPageDrawPair pair;
            pair.leafPatchIndex = leafIndex;
            pair.dirtyPageJobIndex = dirtyPageJobIndex;
            patchPageDrawPairs[pairWriteIndex] = pair;
        } else {
            // Clamp indirect instance count cleanly on extreme saturation so vertex reads never go out of bounds.
            InterlockedMin(indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 1u],
                           virtualShadowMaximumPatchPageDrawPairs);
        }
    }
}
