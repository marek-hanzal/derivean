// Single-command indirect depth-only vertex shader for 4-cascade CascadeShadowRenderer (includes Ring 0 under Band A).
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

uint loadShadowVisibleMeshletIndex(uint slotIndex) {
#ifdef DERIVEAN_DXIL
    return visibleMeshletIndices.Load(slotIndex * 4u);
#else
    return visibleMeshletIndices[slotIndex];
#endif
}

GpuTerrainMeshletVertex loadShadowMeshletVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return meshletVertices.Load<GpuTerrainMeshletVertex>(linearVertexIndex * 32u);
#else
    return meshletVertices[linearVertexIndex];
#endif
}

[shader("vertex")]
TerrainDepthOnlyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                        uint instanceIdentifier : SV_InstanceID) {
    const uint meshletIndex =
        loadShadowVisibleMeshletIndex(drawUniforms.drawOffsetsAndFlags.x + instanceIdentifier);
    const GpuTerrainMeshletVertex vertex =
        loadShadowMeshletVertex(meshletIndex * gpuTerrainMeshletTotalVertexCount + vertexIdentifier);
    return buildTerrainDepthOnlyVertexOutput(
        uniforms, vertex.chartPositionAndSkirt.xz, vertex.chartPositionAndSkirt.y);
}
