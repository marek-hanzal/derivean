// Directional orthographic shadow map vertex shader for @catalog's sharp procedural prismatic cooling column meshlets.
#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"
#include "CatalogPrismaticColumnsShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer prismaticVertices : register(t0, space0);
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms : register(b0, space1);
#else
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
#endif

struct CatalogPrismaticShadowVertexOutput {
    precise float4 clipPosition : SV_Position;
};

PrismaticColumnMeshletVertex loadCatalogShadowPrismaticVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
CatalogPrismaticShadowVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                              uint instanceIdentifier : SV_InstanceID) {
    const PrismaticColumnMeshletVertex vertex =
        loadCatalogShadowPrismaticVertex(instanceIdentifier * prismaticColumnTotalVertexCount + vertexIdentifier);
    CatalogPrismaticShadowVertexOutput output;
    output.clipPosition =
        mul(prismaticUniforms.shadowViewProjection, float4(vertex.chartPositionAndCreviceMask.xyz, 1.0));
    return output;
}
