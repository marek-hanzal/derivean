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
ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
ConstantBuffer<MesoTilePoolUniforms> mesoTilePoolUniforms;
Sampler2DArray mesoElevationDeltaArray;
StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
StructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
RWStructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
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

    // Pass 2: Compute cross-patch smooth normals and write all 81 surface vertices (zero CDLOD morph needed!).
    const uint baseVertexOffset = leafIndex * gpuTerrainMeshletTotalVertexCount;
    for (uint vertexSlot = linearThread; vertexSlot < gpuTerrainMeshletSurfaceVertexCount; vertexSlot += 64u) {
        const uint eastIndex = vertexSlot % gpuTerrainMeshletGridPointsPerSide;
        const uint southIndex = vertexSlot / gpuTerrainMeshletGridPointsPerSide;
        const float eastMeters = patchWestMeters + float(eastIndex) * vertexSpacingMeters;
        const float southMeters = patchNorthMeters + float(southIndex) * vertexSpacingMeters;
        const float centerElevation = sharedElevations[vertexSlot];

        float unusedSlope = 0.0;
        uint unusedMolten = 0u;
        const float heightWest =
            eastIndex > 0u ? sharedElevations[vertexSlot - 1u]
                           : sampleTerrainMeshletSolidElevationMeters(
                                 columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                 float2(eastMeters - vertexSpacingMeters, southMeters), vertexSpacingMeters,
                                 unusedSlope, unusedMolten);
        const float heightEast =
            eastIndex < 8u ? sharedElevations[vertexSlot + 1u]
                           : sampleTerrainMeshletSolidElevationMeters(
                                 columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                 float2(eastMeters + vertexSpacingMeters, southMeters), vertexSpacingMeters,
                                 unusedSlope, unusedMolten);
        const float heightNorth =
            southIndex > 0u ? sharedElevations[vertexSlot - 9u]
                            : sampleTerrainMeshletSolidElevationMeters(
                                  columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                  float2(eastMeters, southMeters - vertexSpacingMeters), vertexSpacingMeters,
                                  unusedSlope, unusedMolten);
        const float heightSouth =
            southIndex < 8u ? sharedElevations[vertexSlot + 9u]
                            : sampleTerrainMeshletSolidElevationMeters(
                                  columnContextClipmap, gridUniforms, mesoElevationDeltaArray, mesoTilePoolUniforms,
                                  float2(eastMeters, southMeters + vertexSpacingMeters), vertexSpacingMeters,
                                  unusedSlope, unusedMolten);

        const float3 chartNormalUnit =
            normalize(float3(heightWest - heightEast, 2.0 * vertexSpacingMeters, heightNorth - heightSouth));
        const float resolvedSlope = max(sharedSlopes[vertexSlot],
                                        length(float2(heightEast - heightWest, heightSouth - heightNorth)) /
                                            max(2.0 * vertexSpacingMeters, 1.0e-3));

        GpuTerrainMeshletVertex vertex;
        vertex.chartPositionAndSkirt = float4(eastMeters, centerElevation, southMeters, 0.0);
        vertex.chartNormalAndSlope = float4(chartNormalUnit, resolvedSlope);
        vertex.morphDeltaAndRingRange = float4(0.0, 0.0, 1.0, patchLevel);
        patchVertices[baseVertexOffset + vertexSlot] = vertex;
    }
    AllMemoryBarrierWithGroupSync();

    // Pass 3: Write 32 watertight downward perimeter skirt vertices sealing arbitrary quadtree depth transitions.
    const float skirtDropMeters = clamp(patchEdgeMeters * 0.14, 0.35, 350.0);
    if (linearThread < gpuTerrainMeshletSkirtVertexCount) {
        const uint topVertexSlot = resolveTerrainMeshletSkirtTopVertex(linearThread);
        GpuTerrainMeshletVertex skirtVertex = patchVertices[baseVertexOffset + topVertexSlot];
        skirtVertex.chartPositionAndSkirt.y -= skirtDropMeters;
        skirtVertex.chartPositionAndSkirt.w = skirtDropMeters;
        patchVertices[baseVertexOffset + gpuTerrainMeshletSurfaceVertexCount + linearThread] = skirtVertex;
    }
}
