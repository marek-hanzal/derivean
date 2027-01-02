#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Hardware additive-blended 9-tap 3x3 tent filter upsample pass (Jiménez 2014, docs/credits.md).
#ifdef DERIVEAN_DXIL
Sampler2D sourceTexture : register(t0, space2) : register(s0, space2);
ConstantBuffer<DualKawaseUpsampleUniforms> uniforms : register(b0, space3);
#else
[[vk::binding(0, 3)]] ConstantBuffer<DualKawaseUpsampleUniforms> uniforms;
[[vk::binding(0, 2)]] Sampler2D sourceTexture : register(t0, space2) : register(s0, space2);
#endif

[shader("fragment")]
float4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float2 textureCoordinate = input.textureCoordinate;
    const float filterRadius = max(uniforms.inverseDestinationAndScatterWeight.w, 0.5);
    const float2 texelStep = uniforms.inverseDestinationAndScatterWeight.xy * (2.0 * filterRadius);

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
    const float3 tentFiltered = sanitizeFilmicRadiance(rawTentFiltered, filmicMaximumSafeHalfFloatRadiance);
    const float scatterWeight = uniforms.inverseDestinationAndScatterWeight.z;
    const float3 contribution = min(
        tentFiltered * scatterWeight,
        float3(filmicMaximumBloomMipRadiance, filmicMaximumBloomMipRadiance, filmicMaximumBloomMipRadiance));
    return float4(contribution, 1.0);
}
