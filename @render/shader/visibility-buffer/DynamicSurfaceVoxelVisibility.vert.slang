// Single-indirect-draw Visibility Buffer vertex shader for all 8 faceted rock boulder archetypes: pulls each
// instance's (firstIndex, indexCount) directly from dynamicVoxels[4*instance + 3].yz with zero CPU archetype loop.
#include "planet-surface/DynamicSurfaceVoxelCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ByteAddressBuffer dynamicVoxels : register(t0, space0);
ByteAddressBuffer boulderVertices : register(t1, space0);
ByteAddressBuffer boulderIndices : register(t2, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<PlanetSurfaceUniforms> uniforms;
[[vk::binding(0, 0)]] StructuredBuffer<float4> dynamicVoxels;
[[vk::binding(1, 0)]] StructuredBuffer<float4> boulderVertices;
[[vk::binding(2, 0)]] StructuredBuffer<uint> boulderIndices;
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

uint loadDynamicBoulderVisibilityIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = boulderIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = boulderIndices[wordIndex];
#endif
    return (packedWord >> ((indexOffset & 1u) * 16u)) & 0xFFFFu;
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
    const uint recordBase = 4u * instanceIdentifier;
    const float4 recordWord3 = loadDynamicVoxelVisibilityWord(recordBase + 3u);
    const uint firstIndex = asuint(recordWord3.y);
    const uint indexCount = asuint(recordWord3.z);

    DynamicSurfaceVoxelVisibilityVertexOutput output;
    output.packedChannelAndDrawHeader = visibilityChannelDynamicSurfaceVoxel << visibilityChannelShiftBits;
    output.resolvedInstanceIndex = instanceIdentifier;
    output.primitiveBitCount = dynamicVoxelPrimitiveBitCount;
    if (vertexIdentifier >= indexCount) {
        output.clipPosition = float4(0.0, 0.0, 0.0, 1.0);
        return output;
    }

    const uint boulderVertexIndex = loadDynamicBoulderVisibilityIndex(firstIndex + vertexIdentifier);
    const uint vertexWordBase = 2u * boulderVertexIndex;
    const DynamicSurfaceVoxelEvaluatedVertex evaluated = evaluateDynamicVoxelVertexTransform(
        loadDynamicVoxelVisibilityWord(recordBase),
        loadDynamicVoxelVisibilityWord(recordBase + 1u),
        loadDynamicVoxelVisibilityWord(recordBase + 2u),
        recordWord3,
        loadBoulderVisibilityVertexWord(vertexWordBase),
        loadBoulderVisibilityVertexWord(vertexWordBase + 1u));

    output.clipPosition = mul(uniforms.viewProjection, float4(evaluated.eyeRelativePositionMeters, 1.0));
    return output;
}
