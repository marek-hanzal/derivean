// Hardware Reverse-Z Visibility Buffer vertex shader for @catalog's sharp procedural prismatic cooling column meshlets.
#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"
#include "CatalogPrismaticColumnsShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer prismaticVertices : register(t0, space0);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space1);
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms : register(b1, space1);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
#endif

struct CatalogPrismaticVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint columnInstanceIndex : TEXCOORD0;
};

PrismaticColumnMeshletVertex loadCatalogPrismaticVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
CatalogPrismaticVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                  uint instanceIdentifier : SV_InstanceID) {
    const PrismaticColumnMeshletVertex vertex =
        loadCatalogPrismaticVertex(instanceIdentifier * prismaticColumnTotalVertexCount + vertexIdentifier);
    CatalogPrismaticVisibilityVertexOutput output;
    output.clipPosition = projectCatalogTurntablePointReverseZ(
        frameUniforms, vertex.chartPositionAndCreviceMask.xyz, prismaticUniforms.shadowParametersAndNearPlane.w);
    output.columnInstanceIndex = instanceIdentifier;
    return output;
}
