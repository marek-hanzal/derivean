#include "planet-surface/VolumetricTerrainCommon.slang"

struct CdlodTerrainBatchUniforms {
    uint baseVertexOffset;
    float morphStartDistanceMeters;
    float morphEndDistanceMeters;
    float observerAltitudeMeters;
    float2 observerChartMeters;
    float reservedZero;
    float reservedOne;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<CdlodTerrainBatchUniforms> batchUniforms : register(b1, space1);
ByteAddressBuffer cdlodVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<CdlodTerrainBatchUniforms> batchUniforms;
StructuredBuffer<float4> cdlodVertices;
#endif

float4 loadCdlodVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return cdlodVertices.Load<float4>(wordIndex * 16u);
#else
    return cdlodVertices[wordIndex];
#endif
}

// Indexed vertex-pull shader for unified 64x64 (65x65 vertex) CDLOD geomorphing terrain tiles (Strugar 2009).
// Morphs elevation and normal continuously between fine LOD L and coarse LOD L+1 using observer-fixed 3D chart
// distance (identical across shadow cascades, camera depth prepass, and Pass-1 opaque shading).
[shader("vertex")]
VolumetricTerrainVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndCoarseElevation = loadCdlodVertexWord(wordBase);
    const float4 fineAndCoarseOctahedralNormals = loadCdlodVertexWord(wordBase + 1u);
    const float4 packedMatterThermalAndAlbedo = loadCdlodVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndCoarseElevation.xz;
    const float2 horizontalDeltaMeters = chartMeters - batchUniforms.observerChartMeters;
    const float altitudeMeters = max(batchUniforms.observerAltitudeMeters, 0.0);
    const float morphDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + altitudeMeters * altitudeMeters);
    const float morphSpanMeters = max(batchUniforms.morphEndDistanceMeters - batchUniforms.morphStartDistanceMeters, 1.0);
    const float morphWeight = saturate((morphDistanceMeters - batchUniforms.morphStartDistanceMeters) / morphSpanMeters);

    float elevationMeters = lerp(positionAndCoarseElevation.y, positionAndCoarseElevation.w, morphWeight);
    const float3 fineUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.xy);
    const float3 coarseUnitNormalChart = decodeOctahedralChartUnitNormal(fineAndCoarseOctahedralNormals.zw);
    float3 unitNormalChart = normalize(lerp(fineUnitNormalChart, coarseUnitNormalChart, morphWeight));

    applyMoltenCrustVerticalHeave(uniforms, chartMeters, morphDistanceMeters, packedMatterThermalAndAlbedo.y,
                                  elevationMeters, unitNormalChart);

    return buildVolumetricTerrainVertexOutput(
        uniforms, chartMeters, elevationMeters, unitNormalChart, asuint(packedMatterThermalAndAlbedo.x),
        packedMatterThermalAndAlbedo.y, packedMatterThermalAndAlbedo.z, packedMatterThermalAndAlbedo.w, 0.0);
}
