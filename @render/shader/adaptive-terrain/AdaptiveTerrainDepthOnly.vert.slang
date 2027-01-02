// Single-command indirect depth-only vertex shader for 4-cascade CascadeShadowRenderer over Unified Adaptive Terrain.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"
#include "planet-surface/PlanetChartProjectionCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer patchVertices : register(t0, space0);
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(0, 0)]] StructuredBuffer<GpuTerrainMeshletVertex> patchVertices;
#endif

GpuTerrainMeshletVertex loadShadowPatchVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return patchVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * gpuTerrainMeshletVertexByteStride);
#else
    return patchVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
TerrainDepthOnlyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                        uint instanceIdentifier : SV_InstanceID) {
    const GpuTerrainMeshletVertex vertex =
        loadShadowPatchVertex(instanceIdentifier * gpuTerrainMeshletTotalVertexCount + vertexIdentifier);
    return buildTerrainDepthOnlyVertexOutput(
        uniforms, vertex.chartPositionAndSkirt.xz, vertex.chartPositionAndSkirt.y);
}
