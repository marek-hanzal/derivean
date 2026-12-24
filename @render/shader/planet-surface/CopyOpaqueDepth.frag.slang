struct OpaqueDepthCopyVertexOutput {
    float4 clipPosition : SV_Position;
    float2 textureCoordinate : TEXCOORD0;
};

struct OpaqueSceneDownsampleOutput {
    float4 downsampledColor : SV_Target0;
    float2 downsampledDepthBounds : SV_Target1;
};

[[vk::binding(0, 2)]] Sampler2D opaqueSceneColorSourceTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Texture2D<float> opaqueDepthSourceTexture : register(t1, space2);
[[vk::binding(1, 2)]] SamplerState opaqueDepthSourceSampler : register(s1, space2);

// Downsamples opaque linear HDR scene color (depth-masked solid-only 2x2 average so void sky depth == 0.0 never
// contaminates edge blocks along 32 m <-> 64 m ocean borders, coastlines, or sea-ice edges) and reversed-Z D32_FLOAT
// depth bounds (.r = 2x2 max closest depth, .g = 2x2 min positive farthest solid depth) to half resolution in one MRT pass.
[shader("fragment")]
OpaqueSceneDownsampleOutput fragmentMain(OpaqueDepthCopyVertexOutput input) {
    uint sourceDepthWidth = 1u;
    uint sourceDepthHeight = 1u;
    opaqueDepthSourceTexture.GetDimensions(sourceDepthWidth, sourceDepthHeight);
    const uint2 blockOrigin = uint2(max(input.clipPosition.xy, float2(0.0, 0.0))) * 2u;
    const uint2 maximumSourcePixel = uint2(max(sourceDepthWidth, 1u) - 1u, max(sourceDepthHeight, 1u) - 1u);
    const float2 inverseSourceSize =
        float2(1.0 / float(max(sourceDepthWidth, 1u)), 1.0 / float(max(sourceDepthHeight, 1u)));
    const float2 coordinate00 = (float2(min(blockOrigin, maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate10 =
        (float2(min(blockOrigin + uint2(1u, 0u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate01 =
        (float2(min(blockOrigin + uint2(0u, 1u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate11 =
        (float2(min(blockOrigin + uint2(1u, 1u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;

    const float depth00 = opaqueDepthSourceTexture.SampleLevel(opaqueDepthSourceSampler, coordinate00, 0.0);
    const float depth10 = opaqueDepthSourceTexture.SampleLevel(opaqueDepthSourceSampler, coordinate10, 0.0);
    const float depth01 = opaqueDepthSourceTexture.SampleLevel(opaqueDepthSourceSampler, coordinate01, 0.0);
    const float depth11 = opaqueDepthSourceTexture.SampleLevel(opaqueDepthSourceSampler, coordinate11, 0.0);
    const float closestDepth = max(max(depth00, depth10), max(depth01, depth11));
    const float positiveDepth00 = depth00 > 0.0 ? depth00 : 2.0;
    const float positiveDepth10 = depth10 > 0.0 ? depth10 : 2.0;
    const float positiveDepth01 = depth01 > 0.0 ? depth01 : 2.0;
    const float positiveDepth11 = depth11 > 0.0 ? depth11 : 2.0;
    const float farthestSolidDepth =
        closestDepth > 0.0 ? min(min(positiveDepth00, positiveDepth10), min(positiveDepth01, positiveDepth11)) : 0.0;

    const float4 color00 = opaqueSceneColorSourceTexture.SampleLevel(coordinate00, 0.0);
    const float4 color10 = opaqueSceneColorSourceTexture.SampleLevel(coordinate10, 0.0);
    const float4 color01 = opaqueSceneColorSourceTexture.SampleLevel(coordinate01, 0.0);
    const float4 color11 = opaqueSceneColorSourceTexture.SampleLevel(coordinate11, 0.0);
    const float solidWeight00 = depth00 > 0.0 ? 1.0 : 0.0;
    const float solidWeight10 = depth10 > 0.0 ? 1.0 : 0.0;
    const float solidWeight01 = depth01 > 0.0 ? 1.0 : 0.0;
    const float solidWeight11 = depth11 > 0.0 ? 1.0 : 0.0;
    const float solidWeightSum = solidWeight00 + solidWeight10 + solidWeight01 + solidWeight11;
    const float4 solidColorSum =
        color00 * solidWeight00 + color10 * solidWeight10 + color01 * solidWeight01 + color11 * solidWeight11;

    OpaqueSceneDownsampleOutput output;
    output.downsampledColor =
        solidWeightSum > 0.0 ? float4((solidColorSum / solidWeightSum).rgb, 1.0) : float4(0.0, 0.0, 0.0, 1.0);
    output.downsampledDepthBounds = float2(closestDepth, farthestSolidDepth);
    return output;
}
