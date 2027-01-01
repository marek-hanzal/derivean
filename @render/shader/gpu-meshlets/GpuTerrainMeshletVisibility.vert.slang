// Single-command indirect Visibility Buffer vertex shader for Band B/C GPU Terrain Meshlets (first_instance = 0).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibleMeshletIndices : register(t0, space0);
ByteAddressBuffer meshletVertices : register(t1, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<GpuTerrainMeshletDrawUniforms> drawUniforms : register(b1, space1);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<GpuTerrainMeshletDrawUniforms> drawUniforms;
StructuredBuffer<uint> visibleMeshletIndices;
StructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
#endif

struct GpuTerrainMeshletVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint meshletIndex : TEXCOORD0;
    float3 chartPositionMeters : TEXCOORD1;
    nointerpolation float4 observerChartAndBandACutout : TEXCOORD2;
};

uint loadVisibleMeshletIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return visibleMeshletIndices.Load(slotIndex * 4u);
#else
    return visibleMeshletIndices[slotIndex];
#endif
}

GpuTerrainMeshletVertex loadMeshletVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return meshletVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return meshletVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
GpuTerrainMeshletVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                   uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadVisibleMeshletIndex(drawUniforms.drawOffsetsAndFlags.x + instanceIdentifier);
    const GpuTerrainMeshletVertex vertex = applyTerrainMeshletCdlodGeomorphing(
        loadMeshletVertex(meshletIndex * gpuTerrainMeshletTotalVertexCount + vertexIdentifier),
        drawUniforms.observerChartAndBandACutout.xz);

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
        uniforms, vertex.chartPositionAndSkirt.xz, vertex.chartPositionAndSkirt.y, unusedOutwardUnit);

    GpuTerrainMeshletVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.meshletIndex = meshletIndex;
    output.chartPositionMeters = vertex.chartPositionAndSkirt.xyz;
    output.observerChartAndBandACutout = drawUniforms.observerChartAndBandACutout;
    return output;
}
