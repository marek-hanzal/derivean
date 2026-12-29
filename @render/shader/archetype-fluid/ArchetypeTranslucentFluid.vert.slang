#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "archetype-fluid/ArchetypeFluidOceanDisplacement.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space1);
Sampler2D oceanWaveSwellFieldTexture : register(t0, space0) : register(s0, space0);
Sampler2D oceanWaveChopFieldTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer fluidVertices : register(t2, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
StructuredBuffer<float4> fluidVertices;
Sampler2D oceanWaveSwellFieldTexture;
Sampler2D oceanWaveChopFieldTexture;
#endif

float4 loadTranslucentFluidVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for per-tile Pass 2 translucent ocean surfaces with live 3D two-scale JONSWAP wave
// displacement evaluated strictly from planet-fixed stereographic coordinates and shared column wave state.
[shader("vertex")]
ArchetypeFluidVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint baseVertexOffset = passUniforms.viewportSizeAndOffsets.x;
    uint resolvedVertexIdentifier = vertexIdentifier;
    float skirtDropMeters = 0.0;
    float4 chartPositionAndDepthMeters;
    if (vertexIdentifier >= archetypeFluidSurfaceVertexCountPerTile) {
        const float skirtBottomElevationMeters =
            loadTranslucentFluidVertexWord(5u * (baseVertexOffset + vertexIdentifier)).y;
        resolvedVertexIdentifier =
            resolveFluidSkirtTopVertexIdentifier(vertexIdentifier - archetypeFluidSurfaceVertexCountPerTile);
        chartPositionAndDepthMeters =
            loadTranslucentFluidVertexWord(5u * (baseVertexOffset + resolvedVertexIdentifier));
        skirtDropMeters = max(chartPositionAndDepthMeters.y - skirtBottomElevationMeters, 0.0);
    } else {
        chartPositionAndDepthMeters =
            loadTranslucentFluidVertexWord(5u * (baseVertexOffset + resolvedVertexIdentifier));
    }
    const uint wordBase = 5u * (baseVertexOffset + resolvedVertexIdentifier);
    return buildDisplacedTranslucentFluidVertexOutput(
        oceanWaveSwellFieldTexture,
        oceanWaveChopFieldTexture,
        chartPositionAndDepthMeters,
        loadTranslucentFluidVertexWord(wordBase + 1u),
        loadTranslucentFluidVertexWord(wordBase + 2u),
        loadTranslucentFluidVertexWord(wordBase + 3u),
        loadTranslucentFluidVertexWord(wordBase + 4u),
        uniforms,
        skirtDropMeters);
}
