#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms : register(b1, space1);
ByteAddressBuffer dynamicVoxels : register(t0, space0);
ByteAddressBuffer boulderVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms;
StructuredBuffer<float4> dynamicVoxels;
StructuredBuffer<float4> boulderVertices;
#endif

float4 loadDynamicVoxelVisibilityWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return dynamicVoxels.Load<float4>(wordIndex * 16u);
#else
    return dynamicVoxels[wordIndex];
#endif
}

float4 loadBoulderVisibilityVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return boulderVertices.Load<float4>(wordIndex * 16u);
#else
    return boulderVertices[wordIndex];
#endif
}

struct DynamicSurfaceVoxelVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    nointerpolation uint resolvedInstanceIndex : TEXCOORD1;
    nointerpolation uint primitiveBitCount : TEXCOORD2;
};

[shader("vertex")]
DynamicSurfaceVoxelVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                     uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = drawUniforms.firstVertexOrInstanceOffset + instanceIdentifier;
    const uint recordBase = 4u * instanceIndex;
    const uint vertexWordBase = 2u * vertexIdentifier;

    const DynamicSurfaceVoxelEvaluatedVertex evaluated = evaluateDynamicVoxelVertexTransform(
        loadDynamicVoxelVisibilityWord(recordBase),
        loadDynamicVoxelVisibilityWord(recordBase + 1u),
        loadDynamicVoxelVisibilityWord(recordBase + 2u),
        loadDynamicVoxelVisibilityWord(recordBase + 3u),
        loadBoulderVisibilityVertexWord(vertexWordBase),
        loadBoulderVisibilityVertexWord(vertexWordBase + 1u));

    DynamicSurfaceVoxelVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(evaluated.eyeRelativePositionMeters, 1.0));
    output.packedChannelAndDrawHeader = drawUniforms.packedChannelAndDrawHeader;
    output.resolvedInstanceIndex = instanceIndex;
    output.primitiveBitCount = dynamicVoxelPrimitiveBitCount;
    return output;
}
