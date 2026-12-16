#include "hdr-bloom/HdrBloomCommon.slang"

[[vk::binding(0, 3)]] ConstantBuffer<HdrBloomUpsampleUniforms> uniforms : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sourceTexture : register(t0, space2) : register(s0, space2);

// 9-tap 3x3 tent filter upsample pass additively blended onto the next finer bloom mip
// (Jimenez 2014, SIGGRAPH Advances in Real-Time Rendering, see docs/credits.md).
[shader("fragment")]
float4 fragmentMain(HdrBloomVertexOutput input) : SV_Target {
    const float2 step = uniforms.texelSizeAndWeights.xy * uniforms.texelSizeAndWeights.z;
    const float2 center = input.textureCoordinate;

    const float3 topLeft = sourceTexture.SampleLevel(center + float2(-step.x, -step.y), 0.0).rgb;
    const float3 topCenter = sourceTexture.SampleLevel(center + float2(0.0, -step.y), 0.0).rgb;
    const float3 topRight = sourceTexture.SampleLevel(center + float2(step.x, -step.y), 0.0).rgb;

    const float3 middleLeft = sourceTexture.SampleLevel(center + float2(-step.x, 0.0), 0.0).rgb;
    const float3 middleCenter = sourceTexture.SampleLevel(center, 0.0).rgb;
    const float3 middleRight = sourceTexture.SampleLevel(center + float2(step.x, 0.0), 0.0).rgb;

    const float3 bottomLeft = sourceTexture.SampleLevel(center + float2(-step.x, step.y), 0.0).rgb;
    const float3 bottomCenter = sourceTexture.SampleLevel(center + float2(0.0, step.y), 0.0).rgb;
    const float3 bottomRight = sourceTexture.SampleLevel(center + float2(step.x, step.y), 0.0).rgb;

    const float3 tentFiltered =
        (middleCenter * 4.0 + (topCenter + middleLeft + middleRight + bottomCenter) * 2.0 +
         (topLeft + topRight + bottomLeft + bottomRight)) *
        (1.0 / 16.0);
    const float scatterWeight = uniforms.texelSizeAndWeights.w;
    return float4(max(tentFiltered, float3(0.0, 0.0, 0.0)) * scatterWeight, 1.0);
}
