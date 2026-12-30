// Single-command indirect depth-only vertex shader for opaque fluid shadow cascades.
#include "gpu-fluid/GpuFluidCommon.slang"
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibleFluidMeshletIndices : register(t0, space0);
ByteAddressBuffer fluidMeshletVertices : register(t1, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<GpuFluidIndirectDrawUniforms> drawUniforms : register(b1, space1);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<GpuFluidIndirectDrawUniforms> drawUniforms;
StructuredBuffer<uint> visibleFluidMeshletIndices;
StructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
#endif

struct GpuOpaqueFluidDepthVertexOutput {
    precise float4 clipPosition : SV_Position;
    float fluidPresence : TEXCOORD0;
};

uint loadOpaqueShadowFluidIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return visibleFluidMeshletIndices.Load(slotIndex * 4u);
#else
    return visibleFluidMeshletIndices[slotIndex];
#endif
}

GpuFluidMeshletVertex loadOpaqueShadowFluidVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return fluidMeshletVertices.Load<GpuFluidMeshletVertex>(linearVertexIndex * gpuFluidMeshletVertexByteStride);
#else
    return fluidMeshletVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
GpuOpaqueFluidDepthVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                           uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadOpaqueShadowFluidIndex(drawUniforms.visibleBaseOffsetAndReserved.x + instanceIdentifier);
    const GpuFluidMeshletVertex vertex =
        loadOpaqueShadowFluidVertex(meshletIndex * gpuTerrainMeshletTotalVertexCount + vertexIdentifier);
    const ArchetypeFluidGnomonicProjection projection = evaluateArchetypeFluidGnomonicProjection(
        vertex.chartPositionAndDepthMeters.xz, vertex.chartPositionAndDepthMeters.y, uniforms.eyeMetersAndRadius);

    GpuOpaqueFluidDepthVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.fluidPresence = unpackGpuFluidMeshletPresence(vertex);
    return output;
}
