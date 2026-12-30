#include "hdr-bloom/HdrBloomCommon.slang"

// Hardware additive-blended 9-tap 3x3 tent filter upsample fragment pass (Jimenez 2014; docs/credits.md).
// Eliminates RWTexture2D simultaneous read-write so bloom mips stay natively in 4 B/px R11G11B10_UFLOAT (-50% VRAM/BW).
#ifdef DERIVEAN_DXIL
Sampler2D sourceTexture : register(t0, space2) : register(s0, space2);
ConstantBuffer<HdrBloomUpsampleUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<HdrBloomUpsampleUniforms> uniforms;
Sampler2D sourceTexture;
#endif

[shader("fragment")]
float4 fragmentMain(HdrBloomVertexOutput input) : SV_Target {
    const float2 textureCoordinate = input.textureCoordinate;
    const float2 texelStep = uniforms.inverseDestinationAndScatterWeight.xy * 2.0;

    const float3 topLeft =
        sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, -texelStep.y), 0.0).rgb;
    const float3 topCenter = sourceTexture.SampleLevel(textureCoordinate + float2(0.0, -texelStep.y), 0.0).rgb;
    const float3 topRight =
        sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, -texelStep.y), 0.0).rgb;

    const float3 middleLeft = sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, 0.0), 0.0).rgb;
    const float3 middleCenter = sourceTexture.SampleLevel(textureCoordinate, 0.0).rgb;
    const float3 middleRight = sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, 0.0), 0.0).rgb;

    const float3 bottomLeft =
        sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, texelStep.y), 0.0).rgb;
    const float3 bottomCenter = sourceTexture.SampleLevel(textureCoordinate + float2(0.0, texelStep.y), 0.0).rgb;
    const float3 bottomRight =
        sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, texelStep.y), 0.0).rgb;

    const float3 rawTentFiltered =
        (middleCenter * 4.0 + (topCenter + middleLeft + middleRight + bottomCenter) * 2.0 +
         (topLeft + topRight + bottomLeft + bottomRight)) *
        (1.0 / 16.0);
    const float3 tentFiltered = sanitizeHdrBloomRadiance(rawTentFiltered, hdrBloomMaximumSafeFloat10Radiance);
    const float scatterWeight = uniforms.inverseDestinationAndScatterWeight.z;
    const float3 contribution =
        min(tentFiltered * scatterWeight,
            float3(hdrBloomMaximumMipContributionRadiance, hdrBloomMaximumMipContributionRadiance,
                   hdrBloomMaximumMipContributionRadiance));
    return float4(contribution, 1.0);
}
