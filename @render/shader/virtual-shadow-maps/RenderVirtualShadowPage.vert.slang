// Indirect dirty-page depth rasterizer vertex shader for Virtual Shadow Maps: projects culled AdaptiveTerrainRenderer
// quadtree leaf patches directly into their assigned 128x128 physical tiles inside the 4096x4096 D32_FLOAT atlas.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer patchVertices : register(t0, space0);
ByteAddressBuffer dirtyPageWorkList : register(t1, space0);
ByteAddressBuffer patchPageDrawPairs : register(t2, space0);
ByteAddressBuffer patchQuantizationBounds : register(t3, space0);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms : register(b0, space1);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms;
[[vk::binding(1, 1)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
[[vk::binding(1, 0)]] StructuredBuffer<VirtualShadowDirtyPageJob> dirtyPageWorkList;
[[vk::binding(2, 0)]] StructuredBuffer<VirtualShadowPatchPageDrawPair> patchPageDrawPairs;
[[vk::binding(3, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds;
#endif

struct RenderVirtualShadowPageVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation float4 tilePixelBounds : TEXCOORD0;
};

GpuTerrainMeshletVertex loadRenderPatchVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return patchVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return patchVertices[linearVertexIndex];
#endif
}

GpuTerrainMeshletQuantizationBounds loadRenderPatchQuantizationBounds(uint leafPatchIndex) {
#ifdef DERIVEAN_DXIL
    return patchQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        leafPatchIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return patchQuantizationBounds[leafPatchIndex];
#endif
}

VirtualShadowDirtyPageJob loadRenderDirtyPageJob(uint jobIndex) {
#ifdef DERIVEAN_DXIL
    return dirtyPageWorkList.Load<VirtualShadowDirtyPageJob>(jobIndex * 48u);
#else
    return dirtyPageWorkList[jobIndex];
#endif
}

VirtualShadowPatchPageDrawPair loadRenderDrawPair(uint pairIndex) {
#ifdef DERIVEAN_DXIL
    return patchPageDrawPairs.Load<VirtualShadowPatchPageDrawPair>(pairIndex * 8u);
#else
    return patchPageDrawPairs[pairIndex];
#endif
}

[shader("vertex")]
RenderVirtualShadowPageVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                               uint instanceIdentifier : SV_InstanceID) {
    const VirtualShadowPatchPageDrawPair pair = loadRenderDrawPair(instanceIdentifier);
    const VirtualShadowDirtyPageJob job = loadRenderDirtyPageJob(pair.dirtyPageJobIndex);
    const GpuTerrainMeshletQuantizationBounds bounds = loadRenderPatchQuantizationBounds(pair.leafPatchIndex);
    bool isSkirtVertex = false;
    const uint storageVertexSlot = resolveTerrainMeshletStorageVertexSlot(vertexIdentifier, isSkirtVertex);
    const GpuTerrainMeshletVertex vertex =
        loadRenderPatchVertex(pair.leafPatchIndex * gpuTerrainMeshletSurfaceVertexCount + storageVertexSlot);
    const float3 chartPositionMeters = unpackGpuTerrainMeshletChartPosition(vertex, bounds, isSkirtVertex);

    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    float3 unusedOutwardUnit;
    const float3 anchorPointMeters = projectPlanetChartPointToAnchorMeters(
        planetRadiusMeters, chartPositionMeters.xz, chartPositionMeters.y, unusedOutwardUnit);
    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowUniforms, anchorPointMeters);

    const float localNormalizedX =
        (lightSpacePointMeters.x - job.pageLightOriginAndSizeMeters.x) * job.pageLightOriginAndSizeMeters.w;
    const float localNormalizedY =
        1.0 - (lightSpacePointMeters.y - job.pageLightOriginAndSizeMeters.y) * job.pageLightOriginAndSizeMeters.w;
    const float inverseAtlasSidePages = 1.0 / float(virtualShadowPhysicalAtlasSidePages);
    const float atlasNormalizedX =
        (float(job.physicalTileAndVirtualSlot.x) + localNormalizedX) * inverseAtlasSidePages;
    const float atlasNormalizedY =
        (float(job.physicalTileAndVirtualSlot.y) + localNormalizedY) * inverseAtlasSidePages;
    const float normalizedDepth =
        (lightSpacePointMeters.z - job.depthRangeAndTilePixelOrigin.x) * job.depthRangeAndTilePixelOrigin.y;

    const float tileOriginPixelX = job.depthRangeAndTilePixelOrigin.z;
    const float tileOriginPixelY = job.depthRangeAndTilePixelOrigin.w;
    const float pageResolutionPixels = float(virtualShadowPageResolutionTexels);

    RenderVirtualShadowPageVertexOutput output;
    output.clipPosition =
        float4(atlasNormalizedX * 2.0 - 1.0, 1.0 - atlasNormalizedY * 2.0, normalizedDepth, 1.0);
    output.tilePixelBounds = float4(tileOriginPixelX, tileOriginPixelY, tileOriginPixelX + pageResolutionPixels,
                                    tileOriginPixelY + pageResolutionPixels);
    return output;
}
