// Depth-only shadow cascade vertex shader for procedural sharp prismatic cooling column meshlets (Cascade 0 & 1).
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer prismaticVertices : register(t0, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
#endif

PrismaticColumnMeshletVertex loadShadowPrismaticColumnVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
TerrainDepthOnlyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                        uint instanceIdentifier : SV_InstanceID) {
    const PrismaticColumnMeshletVertex vertex =
        loadShadowPrismaticColumnVertex(instanceIdentifier * prismaticColumnTotalVertexCount + vertexIdentifier);
    const float3 chartPositionMeters = vertex.chartPositionAndCreviceMask.xyz;
    return buildTerrainDepthOnlyVertexOutput(uniforms, chartPositionMeters.xz, chartPositionMeters.y);
}
