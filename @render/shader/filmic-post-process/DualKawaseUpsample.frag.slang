#include "filmic-post-process/FilmicPostProcessCommon.slang"

// Hardware additive-blended 9-tap 3x3 tent filter upsample pass in native fp16 (Jiménez 2014, docs/credits.md).
#ifdef DERIVEAN_DXIL
Sampler2D<half4> sourceTexture : register(t0, space2) : register(s0, space2);
ConstantBuffer<DualKawaseUpsampleUniforms> uniforms : register(b0, space3);
#else
[[vk::binding(0, 3)]] ConstantBuffer<DualKawaseUpsampleUniforms> uniforms;
[[vk::binding(0, 2)]] Sampler2D<half4> sourceTexture : register(t0, space2) : register(s0, space2);
#endif

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float2 textureCoordinate = input.textureCoordinate;
    const float filterRadius = max(uniforms.inverseDestinationAndScatterWeight.w, 0.5);
    const float2 texelStep = uniforms.inverseDestinationAndScatterWeight.xy * (2.0 * filterRadius);

    // Bloom mip inputs are pre-clamped RGBA16F (<= 16000); sample natively as half3 and sanitize once after summing.
    const half3 topLeft = sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, -texelStep.y), 0.0).rgb;
    const half3 topCenter = sourceTexture.SampleLevel(textureCoordinate + float2(0.0, -texelStep.y), 0.0).rgb;
    const half3 topRight = sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, -texelStep.y), 0.0).rgb;

    const half3 middleLeft = sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, 0.0), 0.0).rgb;
    const half3 middleCenter = sourceTexture.SampleLevel(textureCoordinate, 0.0).rgb;
    const half3 middleRight = sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, 0.0), 0.0).rgb;

    const half3 bottomLeft = sourceTexture.SampleLevel(textureCoordinate + float2(-texelStep.x, texelStep.y), 0.0).rgb;
    const half3 bottomCenter = sourceTexture.SampleLevel(textureCoordinate + float2(0.0, texelStep.y), 0.0).rgb;
    const half3 bottomRight = sourceTexture.SampleLevel(textureCoordinate + float2(texelStep.x, texelStep.y), 0.0).rgb;

    const half centerWeight = half(0.25h);
    const half cardinalWeight = half(0.125h);
    const half cornerWeight = half(0.0625h);
    const half3 rawTentHalf =
        middleCenter * centerWeight +
        (topCenter * cardinalWeight + middleLeft * cardinalWeight + middleRight * cardinalWeight +
         bottomCenter * cardinalWeight) +
        (topLeft * cornerWeight + topRight * cornerWeight + bottomLeft * cornerWeight + bottomRight * cornerWeight);

    const float scatterWeight = max(uniforms.inverseDestinationAndScatterWeight.z, 0.0);
    const half maximumPreScale = half(filmicMaximumBloomMipRadiance / max(scatterWeight, 1.0));
    const half3 sanitizedTent = sanitizeHalfRadiance3(rawTentHalf, maximumPreScale);
    const half3 contribution =
        min(sanitizedTent * half(min(scatterWeight, 4.0)),
            half3(half(filmicMaximumBloomMipRadiance), half(filmicMaximumBloomMipRadiance),
                  half(filmicMaximumBloomMipRadiance)));
    return half4(contribution, half(1.0h));
}
