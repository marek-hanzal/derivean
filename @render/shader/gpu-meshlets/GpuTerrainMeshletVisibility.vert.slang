// Single-command indirect Visibility Buffer vertex shader for Band B/C GPU Terrain Meshlets (first_instance = 0).
#include "gpu-meshlets/GpuTerrainMeshletShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibleMeshletIndices : register(t0, space0);
ByteAddressBuffer meshletVertices : register(t1, space0);
ByteAddressBuffer meshletQuantizationBounds : register(t2, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<GpuTerrainMeshletDrawUniforms> drawUniforms : register(b1, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(1, 1)]] ConstantBuffer<GpuTerrainMeshletDrawUniforms> drawUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibleMeshletIndices;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> meshletVertices;
[[vk::binding(2, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> meshletQuantizationBounds;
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

GpuTerrainMeshletQuantizationBounds loadMeshletQuantizationBounds(uint meshletIndex) {
#ifdef DERIVEAN_DXIL
    return meshletQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        meshletIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return meshletQuantizationBounds[meshletIndex];
#endif
}

[shader("vertex")]
GpuTerrainMeshletVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                   uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadVisibleMeshletIndex(drawUniforms.drawOffsetsAndFlags.x + instanceIdentifier);
    const GpuTerrainMeshletQuantizationBounds bounds = loadMeshletQuantizationBounds(meshletIndex);
    bool isSkirtVertex = false;
    const uint storageVertexSlot = resolveTerrainMeshletStorageVertexSlot(vertexIdentifier, isSkirtVertex);
    const GpuTerrainMeshletVertex vertex =
        loadMeshletVertex(meshletIndex * gpuTerrainMeshletSurfaceVertexCount + storageVertexSlot);
    const float3 chartPositionMeters = unpackGpuTerrainMeshletChartPosition(vertex, bounds, isSkirtVertex);

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
        uniforms, chartPositionMeters.xz, chartPositionMeters.y, unusedOutwardUnit);

    GpuTerrainMeshletVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.meshletIndex = meshletIndex;
    output.chartPositionMeters = chartPositionMeters;
    output.observerChartAndBandACutout = drawUniforms.observerChartAndBandACutout;
    return output;
}
