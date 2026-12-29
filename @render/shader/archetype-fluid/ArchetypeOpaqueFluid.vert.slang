#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeFluidBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer fluidVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeFluidBatchUniforms> batchUniforms;
StructuredBuffer<float4> fluidVertices;
#endif

float4 loadOpaqueFluidVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for per-tile opaque archetype fluids (molten silicate crust and consolidated sea ice).
[shader("vertex")]
ArchetypeFluidVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    uint resolvedVertexIdentifier = vertexIdentifier;
    float skirtDropMeters = 0.0;
    float4 chartPositionAndDepthMeters;
    if (vertexIdentifier >= archetypeFluidSurfaceVertexCountPerTile) {
        const float skirtBottomElevationMeters =
            loadOpaqueFluidVertexWord(5u * (batchUniforms.baseVertexOffset + vertexIdentifier)).y;
        resolvedVertexIdentifier =
            resolveFluidSkirtTopVertexIdentifier(vertexIdentifier - archetypeFluidSurfaceVertexCountPerTile);
        chartPositionAndDepthMeters =
            loadOpaqueFluidVertexWord(5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier));
        skirtDropMeters = max(chartPositionAndDepthMeters.y - skirtBottomElevationMeters, 0.0);
    } else {
        chartPositionAndDepthMeters =
            loadOpaqueFluidVertexWord(5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier));
    }
    const uint wordBase = 5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier);
    return buildArchetypeFluidVertexOutput(
        chartPositionAndDepthMeters,
        loadOpaqueFluidVertexWord(wordBase + 1u),
        loadOpaqueFluidVertexWord(wordBase + 2u),
        loadOpaqueFluidVertexWord(wordBase + 3u),
        loadOpaqueFluidVertexWord(wordBase + 4u),
        uniforms,
        skirtDropMeters);
}
