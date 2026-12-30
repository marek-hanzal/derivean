#include "terrain-tile/CdlodTerrainCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms : register(b1, space1);
ByteAddressBuffer cdlodVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms;
StructuredBuffer<float4> cdlodVertices;
#endif

float4 loadCdlodVisibilityVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return cdlodVertices.Load<float4>(wordIndex * 16u);
#else
    return cdlodVertices[wordIndex];
#endif
}

struct CdlodVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    float3 eyeRelativePointMeters : TEXCOORD1;
    nointerpolation float bandACutoutRadiusMeters : TEXCOORD2;
};

[shader("vertex")]
CdlodVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = drawUniforms.firstVertexOrInstanceOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndCoarseElevation = loadCdlodVisibilityVertexWord(wordBase);
    const float4 packedMatterThermalAndAlbedo = loadCdlodVisibilityVertexWord(wordBase + 2u);

    const float2 chartMeters = positionAndCoarseElevation.xz;
    const float2 observerChartMeters = float2(drawUniforms.observerChartEastMeters, drawUniforms.observerChartSouthMeters);
    const float2 horizontalDeltaMeters = chartMeters - observerChartMeters;
    const float altitudeMeters = max(drawUniforms.observerAltitudeMeters, 0.0);
    const float morphDistanceMeters =
        sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + altitudeMeters * altitudeMeters);
    const float morphSpanMeters =
        max(drawUniforms.morphEndDistanceMeters - drawUniforms.morphStartDistanceMeters, 1.0);
    const float morphWeight =
        saturate((morphDistanceMeters - drawUniforms.morphStartDistanceMeters) / morphSpanMeters);

    float elevationMeters = lerp(positionAndCoarseElevation.y, positionAndCoarseElevation.w, morphWeight);
    float unusedSlopeEast = 0.0;
    float unusedSlopeSouth = 0.0;
    elevationMeters += evaluateMoltenCrustVerticalHeaveMeters(
        uniforms, chartMeters, morphDistanceMeters, packedMatterThermalAndAlbedo.y, unusedSlopeEast, unusedSlopeSouth);

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters =
        projectPlanetChartPointToEyeRelativeMeters(uniforms, chartMeters, elevationMeters, unusedOutwardUnit);

    CdlodVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.packedChannelAndDrawHeader = drawUniforms.packedChannelAndDrawHeader;
    output.eyeRelativePointMeters = eyeRelativePointMeters;
    output.bandACutoutRadiusMeters = asfloat(drawUniforms.categoryCodeOrPrimitiveBits);
    return output;
}
