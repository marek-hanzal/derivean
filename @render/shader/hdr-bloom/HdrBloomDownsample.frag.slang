#include "hdr-bloom/HdrBloomCommon.slang"

[[vk::binding(0, 3)]] ConstantBuffer<HdrBloomDownsampleUniforms> uniforms : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D sourceTexture : register(t0, space2) : register(s0, space2);

float3 sampleDownsampleTap(float2 coordinate, bool prefilter) {
    const float3 raw =
        sanitizeHdrBloomRadiance(sourceTexture.SampleLevel(coordinate, 0.0).rgb, uniforms.texelSizeAndFlags.w);
    return prefilter ? applyPhysicalBloomSoftKnee(raw, uniforms.thresholdAndKnee) : raw;
}

// 13-tap overlapping box downsample pyramid pass with Karis partial-average firefly suppression on pass 0
// (Jimenez 2014, SIGGRAPH Advances in Real-Time Rendering, see docs/credits.md).
[shader("fragment")]
float4 fragmentMain(HdrBloomVertexOutput input) : SV_Target {
    const float2 texel = uniforms.texelSizeAndFlags.xy;
    const float2 center = input.textureCoordinate;
    const bool prefilter = uniforms.texelSizeAndFlags.z > 0.5;

    const float3 tapTopLeft = sampleDownsampleTap(center + float2(-2.0, -2.0) * texel, prefilter);
    const float3 tapTopCenter = sampleDownsampleTap(center + float2(0.0, -2.0) * texel, prefilter);
    const float3 tapTopRight = sampleDownsampleTap(center + float2(2.0, -2.0) * texel, prefilter);

    const float3 tapInnerTopLeft = sampleDownsampleTap(center + float2(-1.0, -1.0) * texel, prefilter);
    const float3 tapInnerTopRight = sampleDownsampleTap(center + float2(1.0, -1.0) * texel, prefilter);

    const float3 tapMiddleLeft = sampleDownsampleTap(center + float2(-2.0, 0.0) * texel, prefilter);
    const float3 tapCenter = sampleDownsampleTap(center, prefilter);
    const float3 tapMiddleRight = sampleDownsampleTap(center + float2(2.0, 0.0) * texel, prefilter);

    const float3 tapInnerBottomLeft = sampleDownsampleTap(center + float2(-1.0, 1.0) * texel, prefilter);
    const float3 tapInnerBottomRight = sampleDownsampleTap(center + float2(1.0, 1.0) * texel, prefilter);

    const float3 tapBottomLeft = sampleDownsampleTap(center + float2(-2.0, 2.0) * texel, prefilter);
    const float3 tapBottomCenter = sampleDownsampleTap(center + float2(0.0, 2.0) * texel, prefilter);
    const float3 tapBottomRight = sampleDownsampleTap(center + float2(2.0, 2.0) * texel, prefilter);

    if (prefilter) {
        const float3 groupCenter =
            0.25 * (tapInnerTopLeft + tapInnerTopRight + tapInnerBottomLeft + tapInnerBottomRight);
        const float3 groupTopLeft = 0.25 * (tapTopLeft + tapTopCenter + tapMiddleLeft + tapCenter);
        const float3 groupTopRight = 0.25 * (tapTopCenter + tapTopRight + tapCenter + tapMiddleRight);
        const float3 groupBottomLeft = 0.25 * (tapMiddleLeft + tapCenter + tapBottomLeft + tapBottomCenter);
        const float3 groupBottomRight = 0.25 * (tapCenter + tapMiddleRight + tapBottomCenter + tapBottomRight);

        const float weightCenter = 0.5 * evaluateBloomKarisWeight(groupCenter);
        const float weightTopLeft = 0.125 * evaluateBloomKarisWeight(groupTopLeft);
        const float weightTopRight = 0.125 * evaluateBloomKarisWeight(groupTopRight);
        const float weightBottomLeft = 0.125 * evaluateBloomKarisWeight(groupBottomLeft);
        const float weightBottomRight = 0.125 * evaluateBloomKarisWeight(groupBottomRight);
        const float totalWeight =
            max(weightCenter + weightTopLeft + weightTopRight + weightBottomLeft + weightBottomRight, 1.0e-5);
        const float3 result = (groupCenter * weightCenter + groupTopLeft * weightTopLeft +
                               groupTopRight * weightTopRight + groupBottomLeft * weightBottomLeft +
                               groupBottomRight * weightBottomRight) /
                              totalWeight;
        return float4(max(result, float3(0.0, 0.0, 0.0)), 1.0);
    }

    const float3 result =
        tapCenter * 0.125 +
        (tapTopLeft + tapTopRight + tapBottomLeft + tapBottomRight) * 0.03125 +
        (tapTopCenter + tapMiddleLeft + tapMiddleRight + tapBottomCenter) * 0.0625 +
        (tapInnerTopLeft + tapInnerTopRight + tapInnerBottomLeft + tapInnerBottomRight) * 0.125;
    return float4(max(result, float3(0.0, 0.0, 0.0)), 1.0);
}
