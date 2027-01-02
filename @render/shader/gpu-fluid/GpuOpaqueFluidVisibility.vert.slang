// Single-command indirect Visibility Buffer vertex shader for GPU Opaque Fluid Meshlets (consolidated sea ice).
#include "gpu-fluid/GpuFluidCommon.slang"
#include "gpu-fluid/GpuFluidMeshletShared.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibleFluidMeshletIndices : register(t0, space0);
ByteAddressBuffer fluidMeshletVertices : register(t1, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<GpuFluidIndirectDrawUniforms> drawUniforms : register(b1, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 1)]] ConstantBuffer<GpuFluidIndirectDrawUniforms> drawUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibleFluidMeshletIndices;
[[vk::binding(1, 0)]] StructuredBuffer<GpuFluidMeshletVertex> fluidMeshletVertices;
#endif

struct GpuOpaqueFluidVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint meshletIndex : TEXCOORD0;
    float fluidPresence : TEXCOORD1;
};

uint loadOpaqueVisibleFluidIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return visibleFluidMeshletIndices.Load(slotIndex * 4u);
#else
    return visibleFluidMeshletIndices[slotIndex];
#endif
}

GpuFluidMeshletVertex loadOpaqueFluidVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return fluidMeshletVertices.Load<GpuFluidMeshletVertex>(linearVertexIndex * gpuFluidMeshletVertexByteStride);
#else
    return fluidMeshletVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
GpuOpaqueFluidVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadOpaqueVisibleFluidIndex(drawUniforms.visibleBaseOffsetAndReserved.x + instanceIdentifier);
    const GpuFluidMeshletVertex vertex =
        loadOpaqueFluidVertex(meshletIndex * gpuTerrainMeshletTotalVertexCount + vertexIdentifier);
    const ArchetypeFluidGnomonicProjection projection = evaluateArchetypeFluidGnomonicProjection(
        vertex.chartPositionAndDepthMeters.xz, vertex.chartPositionAndDepthMeters.y, uniforms.eyeMetersAndRadius);

    GpuOpaqueFluidVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.meshletIndex = meshletIndex;
    output.fluidPresence = unpackGpuFluidMeshletPresence(vertex);
    return output;
}
