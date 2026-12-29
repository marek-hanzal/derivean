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

struct ArchetypeOpaqueFluidDepthVertexOutput {
    precise float4 clipPosition : SV_Position;
    float fluidPresence : TEXCOORD0;
};

float4 loadOpaqueFluidDepthVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

// Minimal depth-only vertex shader for opaque FluidChannel tiles (consolidated sea-ice and molten silicate crust)
// matching ArchetypeOpaqueFluid.vert clip positions bit-for-bit across depth prepass and 4 shadow cascades.
[shader("vertex")]
ArchetypeOpaqueFluidDepthVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    uint resolvedVertexIdentifier = vertexIdentifier;
    float skirtDropMeters = 0.0;
    float4 chartPositionAndDepthMeters;
    if (vertexIdentifier >= archetypeFluidSurfaceVertexCountPerTile) {
        const float skirtBottomElevationMeters =
            loadOpaqueFluidDepthVertexWord(5u * (batchUniforms.baseVertexOffset + vertexIdentifier)).y;
        resolvedVertexIdentifier =
            resolveFluidSkirtTopVertexIdentifier(vertexIdentifier - archetypeFluidSurfaceVertexCountPerTile);
        chartPositionAndDepthMeters =
            loadOpaqueFluidDepthVertexWord(5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier));
        skirtDropMeters = max(chartPositionAndDepthMeters.y - skirtBottomElevationMeters, 0.0);
    } else {
        chartPositionAndDepthMeters =
            loadOpaqueFluidDepthVertexWord(5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier));
    }
    const uint wordBase = 5u * (batchUniforms.baseVertexOffset + resolvedVertexIdentifier);
    const float4 meltIcePresenceAndVelocity = loadOpaqueFluidDepthVertexWord(wordBase + 2u);
    const float projectedElevationMeters = chartPositionAndDepthMeters.y - max(skirtDropMeters, 0.0);
    const ArchetypeFluidGnomonicProjection projection = evaluateArchetypeFluidGnomonicProjection(
        chartPositionAndDepthMeters.xz, projectedElevationMeters, uniforms.eyeMetersAndRadius);

    ArchetypeOpaqueFluidDepthVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.fluidPresence = saturate(meltIcePresenceAndVelocity.z);
    return output;
}
