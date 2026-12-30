#include "archetype-instances/ArchetypeInstanceCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<ArchetypeInstanceBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer instanceRecords : register(t0, space0);
ByteAddressBuffer baseMeshVertices : register(t1, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<ArchetypeInstanceBatchUniforms> batchUniforms;
StructuredBuffer<float4> instanceRecords;
StructuredBuffer<float4> baseMeshVertices;
#endif

float4 loadInstanceRecordWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return instanceRecords.Load<float4>(wordIndex * 16u);
#else
    return instanceRecords[wordIndex];
#endif
}

float4 loadBaseMeshVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return baseMeshVertices.Load<float4>(wordIndex * 16u);
#else
    return baseMeshVertices[wordIndex];
#endif
}

// Shadow-cascade vertex pull shader for instanced procedural micro-clutter (categories 1U..5U).
// Shares evaluateArchetypeInstanceVertexTransform bit-for-bit with ArchetypeInstanceVisibility.vert.slang.
[shader("vertex")]
ArchetypeInstanceVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint instanceIndex = batchUniforms.firstInstanceOffset + instanceIdentifier;
    const uint recordWordBase = 4u * instanceIndex;
    const uint vertexWordBase = 2u * vertexIdentifier;

    const ArchetypeInstanceEvaluatedVertex evaluated = evaluateArchetypeInstanceVertexTransform(
        uniforms, float2(batchUniforms.observerChartEastMeters, batchUniforms.observerChartSouthMeters),
        batchUniforms.observerAltitudeMeters, batchUniforms.categoryCode,
        loadInstanceRecordWord(recordWordBase), loadInstanceRecordWord(recordWordBase + 1u),
        loadInstanceRecordWord(recordWordBase + 2u), loadInstanceRecordWord(recordWordBase + 3u),
        loadBaseMeshVertexWord(vertexWordBase), loadBaseMeshVertexWord(vertexWordBase + 1u));

    ArchetypeInstanceVertexOutput output = (ArchetypeInstanceVertexOutput)0;
    if (evaluated.culledByDistanceFade) {
        output.clipPosition = float4(2.0, 2.0, 2.0, 1.0);
        return output;
    }
    output.clipPosition = mul(uniforms.viewProjection, float4(evaluated.eyeRelativeVertexMeters, 1.0));
    output.worldCurvedNormal = evaluated.worldCurvedNormal;
    output.localObjectPositionMeters = evaluated.localObjectPositionMeters;
    output.surfaceOffsetFromEyeMeters = evaluated.eyeRelativeVertexMeters;
    output.linearAlbedoAndRoughness = evaluated.linearAlbedoAndRoughness;
    output.thermalHeightAndOcclusion = evaluated.thermalHeightAndOcclusion;
    output.chartPositionMeters = evaluated.anchorChartMeters;
    output.categoryCode = evaluated.categoryCode;
    output.deterministicSeed = evaluated.deterministicSeed;
    return output;
}
