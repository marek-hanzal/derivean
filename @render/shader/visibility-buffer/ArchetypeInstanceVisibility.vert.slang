#include "archetype-instances/ArchetypeInstanceCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms : register(b1, space1);
ByteAddressBuffer instanceRecords : register(t0, space0);
ByteAddressBuffer baseMeshVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms;
StructuredBuffer<float4> instanceRecords;
StructuredBuffer<float4> baseMeshVertices;
#endif

float4 loadInstanceVisibilityRecordWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return instanceRecords.Load<float4>(wordIndex * 16u);
#else
    return instanceRecords[wordIndex];
#endif
}

float4 loadInstanceVisibilityBaseMeshWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return baseMeshVertices.Load<float4>(wordIndex * 16u);
#else
    return baseMeshVertices[wordIndex];
#endif
}

struct ArchetypeInstanceVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    nointerpolation uint resolvedInstanceIndex : TEXCOORD1;
    nointerpolation uint primitiveBitCount : TEXCOORD2;
};

[shader("vertex")]
ArchetypeInstanceVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID,
                                                   uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = drawUniforms.firstVertexOrInstanceOffset + instanceIdentifier;
    const uint recordWordBase = 4u * instanceIndex;
    const uint vertexWordBase = 2u * vertexIdentifier;

    const ArchetypeInstanceEvaluatedVertex evaluated = evaluateArchetypeInstanceVertexTransform(
        uniforms, float2(drawUniforms.observerChartEastMeters, drawUniforms.observerChartSouthMeters),
        drawUniforms.observerAltitudeMeters, drawUniforms.categoryCodeOrPrimitiveBits,
        loadInstanceVisibilityRecordWord(recordWordBase),
        loadInstanceVisibilityRecordWord(recordWordBase + 1u),
        loadInstanceVisibilityRecordWord(recordWordBase + 2u),
        loadInstanceVisibilityRecordWord(recordWordBase + 3u),
        loadInstanceVisibilityBaseMeshWord(vertexWordBase),
        loadInstanceVisibilityBaseMeshWord(vertexWordBase + 1u));

    ArchetypeInstanceVisibilityVertexOutput output;
    output.packedChannelAndDrawHeader = drawUniforms.packedChannelAndDrawHeader;
    output.resolvedInstanceIndex = instanceIndex;
    output.primitiveBitCount = archetypeInstancePrimitiveBitCount;
    if (evaluated.culledByDistanceFade) {
        output.clipPosition = float4(2.0, 2.0, 2.0, 1.0);
        return output;
    }
    output.clipPosition = mul(uniforms.viewProjection, float4(evaluated.eyeRelativeVertexMeters, 1.0));
    return output;
}
