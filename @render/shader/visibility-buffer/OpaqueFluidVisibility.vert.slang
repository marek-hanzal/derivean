#include "archetype-fluid/ArchetypeFluidCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms : register(b1, space1);
ByteAddressBuffer fluidVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms;
StructuredBuffer<float4> fluidVertices;
#endif

float4 loadOpaqueFluidVisibilityVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return fluidVertices.Load<float4>(wordIndex * 16u);
#else
    return fluidVertices[wordIndex];
#endif
}

struct OpaqueFluidVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    float fluidPresence : TEXCOORD1;
};

[shader("vertex")]
OpaqueFluidVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    uint resolvedVertexIdentifier = vertexIdentifier;
    float skirtDropMeters = 0.0;
    float4 chartPositionAndDepthMeters;
    if (vertexIdentifier >= archetypeFluidSurfaceVertexCountPerTile) {
        const float skirtBottomElevationMeters =
            loadOpaqueFluidVisibilityVertexWord(5u * (drawUniforms.firstVertexOrInstanceOffset + vertexIdentifier)).y;
        resolvedVertexIdentifier =
            resolveFluidSkirtTopVertexIdentifier(vertexIdentifier - archetypeFluidSurfaceVertexCountPerTile);
        chartPositionAndDepthMeters = loadOpaqueFluidVisibilityVertexWord(
            5u * (drawUniforms.firstVertexOrInstanceOffset + resolvedVertexIdentifier));
        skirtDropMeters = max(chartPositionAndDepthMeters.y - skirtBottomElevationMeters, 0.0);
    } else {
        chartPositionAndDepthMeters = loadOpaqueFluidVisibilityVertexWord(
            5u * (drawUniforms.firstVertexOrInstanceOffset + resolvedVertexIdentifier));
    }
    const uint wordBase = 5u * (drawUniforms.firstVertexOrInstanceOffset + resolvedVertexIdentifier);
    const float4 meltIcePresenceAndVelocity = loadOpaqueFluidVisibilityVertexWord(wordBase + 2u);
    const float projectedElevationMeters = chartPositionAndDepthMeters.y - max(skirtDropMeters, 0.0);
    const ArchetypeFluidGnomonicProjection projection = evaluateArchetypeFluidGnomonicProjection(
        chartPositionAndDepthMeters.xz, projectedElevationMeters, uniforms.eyeMetersAndRadius);

    OpaqueFluidVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(projection.eyeRelativePointMeters, 1.0));
    output.packedChannelAndDrawHeader = drawUniforms.packedChannelAndDrawHeader;
    output.fluidPresence = saturate(meltIcePresenceAndVelocity.z);
    return output;
}
