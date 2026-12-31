// Hardware Visibility Buffer vertex shader for procedural sharp prismatic cooling column meshlets (Channel 2).
#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "prismatic-meshlets/PrismaticColumnMeshletShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer prismaticVertices : register(t0, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
#endif

struct PrismaticColumnVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint columnInstanceIndex : TEXCOORD0;
};

PrismaticColumnMeshletVertex loadPrismaticColumnVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
PrismaticColumnVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                 uint instanceIdentifier : SV_InstanceID) {
    const PrismaticColumnMeshletVertex vertex =
        loadPrismaticColumnVertex(instanceIdentifier * prismaticColumnTotalVertexCount + vertexIdentifier);
    const float3 chartPositionMeters = vertex.chartPositionAndCreviceMask.xyz;

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
        uniforms, chartPositionMeters.xz, chartPositionMeters.y, unusedOutwardUnit);

    PrismaticColumnVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.columnInstanceIndex = instanceIdentifier;
    return output;
}
