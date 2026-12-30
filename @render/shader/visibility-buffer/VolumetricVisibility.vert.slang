#include "planet-surface/VolumetricTerrainCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space1);
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms : register(b1, space1);
ByteAddressBuffer volumetricVertices : register(t0, space0);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<VisibilityDrawPushUniforms> drawUniforms;
StructuredBuffer<float4> volumetricVertices;
#endif

float4 loadVolumetricVisibilityVertexWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return volumetricVertices.Load<float4>(wordIndex * 16u);
#else
    return volumetricVertices[wordIndex];
#endif
}

struct VolumetricVisibilityVertexOutput {
    precise float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
};

[shader("vertex")]
VolumetricVisibilityVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    const uint vertexIndex = drawUniforms.firstVertexOrInstanceOffset + vertexIdentifier;
    const uint wordBase = 3u * vertexIndex;
    const float4 positionAndPackedMaterial = loadVolumetricVisibilityVertexWord(wordBase);

    const float2 chartMeters = positionAndPackedMaterial.xz;
    float elevationMeters = positionAndPackedMaterial.y;
    if (uniforms.solarIrradianceAndLightingOptions.y > 0.0) {
        const float4 octahedralNormalAndThermalAlbedo = loadVolumetricVisibilityVertexWord(wordBase + 1u);
        const float2 observerChartMeters =
            float2(uniforms.chartEastWorldAndReserved.w, uniforms.chartSouthWorldAndReserved.w);
        const float observerAltitudeMeters = max(uniforms.chartUpWorldAndReserved.w, 0.0);
        const float2 horizontalDeltaMeters = chartMeters - observerChartMeters;
        const float observerDistanceMeters =
            sqrt(dot(horizontalDeltaMeters, horizontalDeltaMeters) + observerAltitudeMeters * observerAltitudeMeters);
        float unusedSlopeEast = 0.0;
        float unusedSlopeSouth = 0.0;
        elevationMeters += evaluateMoltenCrustVerticalHeaveMeters(
            uniforms, chartMeters, observerDistanceMeters, octahedralNormalAndThermalAlbedo.z, unusedSlopeEast,
            unusedSlopeSouth);
    }

    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters =
        projectPlanetChartPointToEyeRelativeMeters(uniforms, chartMeters, elevationMeters, unusedOutwardUnit);

    VolumetricVisibilityVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    output.packedChannelAndDrawHeader = drawUniforms.packedChannelAndDrawHeader;
    return output;
}
