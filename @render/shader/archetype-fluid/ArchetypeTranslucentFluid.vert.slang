#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms : register(b1, space1);
ByteAddressBuffer fluidVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeTranslucentFluidPassUniforms> passUniforms;
StructuredBuffer<float4> fluidVertices;
#endif

float4 loadTranslucentFluidVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for per-tile Pass 2 translucent archetype fluid surfaces (liquid water with optional ice).
[shader("vertex")]
ArchetypeFluidVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = passUniforms.viewportSizeAndOffsets.x + vertexIdentifier;
    const uint wordBase = 4u * vertexIndex;
    return buildArchetypeFluidVertexOutput(
        loadTranslucentFluidVertexWord(wordBase),
        loadTranslucentFluidVertexWord(wordBase + 1u),
        loadTranslucentFluidVertexWord(wordBase + 2u),
        loadTranslucentFluidVertexWord(wordBase + 3u),
        uniforms);
}
