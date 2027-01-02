// Synthesizes 81 surface vertices + 32 downward watertight perimeter skirt vertices for each active adaptive
// quadtree leaf patch into standard GpuTerrainMeshletVertex layout (shared directly with ResolveGpuMeshletVisibility).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "gpu-meshlets/GpuTerrainMeshletSampling.slang"

#ifdef DERIVEAN_DXIL
Sampler2DArray mesoElevationDeltaArray : register(t0, space0) : register(s0, space0);
ByteAddressBuffer columnContextClipmap : register(t1, space0);
ByteAddressBuffer leafPatchNodes : register(t2, space0);
RWStructuredBuffer<GpuTerrainMeshletVertex> patchVertices : register(u0, space1);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b0, space2);
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
[[vk::binding(0, 0)]] Sampler2DArray mesoElevationDeltaArray;
[[vk::binding(1, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(2, 0)]] StructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
[[vk::binding(0, 1)]] RWStructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
#endif

groupshared float sharedElevations[gpuTerrainMeshletSurfaceVertexCount];
groupshared float sharedSlopes[gpuTerrainMeshletSurfaceVertexCount];

AdaptiveTerrainQuadtreeNode loadLeafPatchNode(uint leafIndex) {
#ifdef DERIVEAN_DXIL
    return leafPatchNodes.Load<AdaptiveTerrainQuadtreeNode>(leafIndex * 16u);
#else
    return leafPatchNodes[leafIndex];
#endif
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint leafIndex = groupIdentifier.x;
    if (leafIndex >= adaptiveTerrainMaximumLeafPatches) {
        return;
    }

    const AdaptiveTerrainQuadtreeNode node = loadLeafPatchNode(leafIndex);
    const float patchWestMeters = node.originEdgeAndLevel.x;
    const float patchNorthMeters = node.originEdgeAndLevel.y;
    const float patchEdgeMeters = node.originEdgeAndLevel.z;
    const float patchLevel = node.originEdgeAndLevel.w;
    const float vertexSpacingMeters = patchEdgeMeters * (1.0 / float(gpuTerrainMeshletQuadsPerSide));
    const uint linearThread = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;

    // Pass 1: Sample all 81 (9x9) surface vertex elevations into groupshared memory from ONE unified height truth.
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float2 chartPositionMeters = float2(
            patchWestMeters + float(eastIndex) * vertexSpacingMeters,
            patchNorthMeters + float(southIndex) * vertexSpacingMeters);
        float slope = 0.0;
        uint unusedMolten = 0u;
        sharedElevations[vertexSlot] = sampleTerrainMeshletSolidElevationMeters(
            columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms, chartPositionMeters,
            vertexSpacingMeters, slope, unusedMolten);
        sharedSlopes[vertexSlot] = slope;
    }
    GroupMemoryBarrierWithGroupSync();

    // Pass 2: Compute in-patch finite-difference normals (zero extra border texture fetches!) and write all 81 vertices.
    const uint baseVertexOffset = leafIndex * gpuTerrainMeshletTotalVertexCount;
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float eastMeters = patchWestMeters + float(eastIndex) * vertexSpacingMeters;
        const float southMeters = patchNorthMeters + float(southIndex) * vertexSpacingMeters;
        const float centerElevation = sharedElevations[vertexSlot];

        const float heightWest = sharedElevations[eastIndex > 0u ? (vertexSlot - 1u) : vertexSlot];
        const float heightEast = sharedElevations[eastIndex < 8u ? (vertexSlot + 1u) : vertexSlot];
        const float heightNorth = sharedElevations[southIndex > 0u ? (vertexSlot - 9u) : vertexSlot];
        const float heightSouth = sharedElevations[southIndex < 8u ? (vertexSlot + 9u) : vertexSlot];
        const float spanEastMeters = ((eastIndex > 0u && eastIndex < 8u) ? 2.0 : 1.0) * vertexSpacingMeters;
        const float spanSouthMeters = ((southIndex > 0u && southIndex < 8u) ? 2.0 : 1.0) * vertexSpacingMeters;

        const float slopeEast = (heightEast - heightWest) / max(spanEastMeters, 1.0e-3);
        const float slopeSouth = (heightSouth - heightNorth) / max(spanSouthMeters, 1.0e-3);
        const float3 chartNormalUnit = normalize(float3(-slopeEast, 1.0, -slopeSouth));
        const float resolvedSlope = max(sharedSlopes[vertexSlot], length(float2(slopeEast, slopeSouth)));

        GpuTerrainMeshletVertex vertex;
        vertex.chartPositionAndSkirt = float4(eastMeters, centerElevation, southMeters, 0.0);
        vertex.chartNormalAndSlope = float4(chartNormalUnit, resolvedSlope);
        vertex.morphDeltaAndRingRange = float4(0.0, 0.0, 1.0, patchLevel);
        patchVertices[baseVertexOffset + vertexSlot] = vertex;
    }
    AllMemoryBarrierWithGroupSync();

    // Pass 3: Write 32 watertight downward perimeter skirt vertices sealing arbitrary quadtree depth transitions.
    const float skirtDropMeters = clamp(patchEdgeMeters * 0.08, 0.25, 180.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuTerrainMeshletVertex skirtVertex = patchVertices[baseVertexOffset + topVertexSlot];
        skirtVertex.chartPositionAndSkirt.y -= skirtDropMeters;
        skirtVertex.chartPositionAndSkirt.w = skirtDropMeters;
        patchVertices[baseVertexOffset + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }
}
