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

float4 loadCdlodDepthVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return cdlodVertices.Load<float4>(wordIndex * 16u);
#else
    return cdlodVertices[wordIndex];
#endif
}

// Dedicated minimal depth-only vertex shader for 64x64 CDLOD tiles across 4 shadow cascades + camera depth prepass.
// Outputs strictly SV_Position (16 B vs 176 B) while matching CdlodTerrain.vert bit-for-bit via shared helpers.
[shader("vertex")]
TerrainDepthOnlyVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = batchUniforms.baseVertexOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndCoarseElevation = loadCdlodDepthVertexWord(wordBase);

    const float2 chartMeters = positionAndCoarseElevation.xz;
    const float2 horizontalDeltaMeters = chartMeters - batchUniforms.observerChartMeters;
    const float altitudeMeters = max(batchUniforms.observerAltitudeMeters, 0.0);
    const float morphDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + altitudeMeters * altitudeMeters);
    const float morphSpanMeters = max(batchUniforms.morphEndDistanceMeters - batchUniforms.morphStartDistanceMeters, 1.0);
    const float morphWeight = saturate((morphDistanceMeters - batchUniforms.morphStartDistanceMeters) / morphSpanMeters);

    float elevationMeters = lerp(positionAndCoarseElevation.y, positionAndCoarseElevation.w, morphWeight);
    if (uniforms.solarIrradianceAndLightingOptions.y > 0.0) {
        const float4 packedMatterThermalAndAlbedo = loadCdlodDepthVertexWord(wordBase + 2u);
        float unusedSlopeEast;
        float unusedSlopeSouth;
        elevationMeters += evaluateMoltenCrustVerticalHeaveMeters(
            uniforms, chartMeters, morphDistanceMeters, packedMatterThermalAndAlbedo.y, unusedSlopeEast,
            unusedSlopeSouth);
    }

    return buildTerrainDepthOnlyVertexOutput(uniforms, chartMeters, elevationMeters);
}
