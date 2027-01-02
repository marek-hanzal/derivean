// Single-command indirect Visibility Buffer vertex shader for Unified Adaptive GPU Terrain Quadtree leaves
// (writes Channel 1 into Unified Visibility Buffer with zero Band A cutout and 100% TBDR Early-Z).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer patchVertices : register(t0, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
#endif

struct AdaptiveTerrainVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint leafIndex : TEXCOORD0;
    float3 chartPositionMeters : TEXCOORD1;
    nointerpolation float4 observerChartAndBandACutout : TEXCOORD2;
};

GpuTerrainMeshletVertex loadPatchVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return patchVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return patchVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
AdaptiveTerrainVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                 uint instanceIdentifier : SV_InstanceID) {
    const GpuTerrainMeshletVertex vertex =
        loadPatchVertex(instanceIdentifier * gpuTerrainMeshletTotalVertexCount + vertexIdentifier);

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
        uniforms, vertex.chartPositionAndSkirt.xz, vertex.chartPositionAndSkirt.y, unusedOutwardUnit);

    AdaptiveTerrainVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.leafIndex = instanceIdentifier;
    output.chartPositionMeters = vertex.chartPositionAndSkirt.xyz;
    output.observerChartAndBandACutout = float4(0.0, 0.0, 0.0, 0.0);
    return output;
}
