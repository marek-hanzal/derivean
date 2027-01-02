// Single-command indirect Visibility Buffer vertex shader for Unified Adaptive GPU Terrain Quadtree leaves
// (writes Channel 1 into Unified Visibility Buffer with zero Band A cutout and 100% TBDR Early-Z).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer patchVertices : register(t0, space0);
ByteAddressBuffer patchQuantizationBounds : register(t1, space0);
ByteAddressBuffer hardwareVisibleLeafIndices : register(t2, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
[[vk::binding(1, 0)]] StructuredBuffer<GpuTerrainMeshletQuantizationBounds> patchQuantizationBounds;
[[vk::binding(2, 0)]] StructuredBuffer<uint> hardwareVisibleLeafIndices;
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

GpuTerrainMeshletQuantizationBounds loadPatchQuantizationBounds(uint leafIndex) {
#ifdef DERIVEAN_DXIL
    return patchQuantizationBounds.Load<GpuTerrainMeshletQuantizationBounds>(
        leafIndex * gpuTerrainMeshletQuantizationBoundsByteStride);
#else
    return patchQuantizationBounds[leafIndex];
#endif
}

uint loadHardwareVisibleLeafIndex(uint instanceIdentifier) {
#ifdef DERIVEAN_DXIL
    return hardwareVisibleLeafIndices.Load(instanceIdentifier * 4u);
#else
    return hardwareVisibleLeafIndices[instanceIdentifier];
#endif
}

[shader("vertex")]
AdaptiveTerrainVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                 uint instanceIdentifier : SV_InstanceID) {
    const uint leafIndex = loadHardwareVisibleLeafIndex(instanceIdentifier);
    const GpuTerrainMeshletQuantizationBounds bounds = loadPatchQuantizationBounds(leafIndex);
    bool isSkirtVertex = false;
    const uint storageVertexSlot = resolveTerrainMeshletStorageVertexSlot(vertexIdentifier, isSkirtVertex);
    const GpuTerrainMeshletVertex vertex =
        loadPatchVertex(leafIndex * gpuTerrainMeshletSurfaceVertexCount + storageVertexSlot);
    const float3 chartPositionMeters = unpackGpuTerrainMeshletChartPosition(vertex, bounds, isSkirtVertex);

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters = projectPlanetChartPointToEyeRelativeMeters(
        uniforms, chartPositionMeters.xz, chartPositionMeters.y, unusedOutwardUnit);

    AdaptiveTerrainVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.leafIndex = leafIndex;
    output.chartPositionMeters = chartPositionMeters;
    output.observerChartAndBandACutout = float4(0.0, 0.0, 0.0, 0.0);
    return output;
}
