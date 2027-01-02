#include "filmic-post-process/FilmicPostProcessCommon.slang"

struct OpaqueSceneDownsampleOutput {
    float4 downsampledColor : SV_Target0;
    float2 downsampledDepthBounds : SV_Target1;
};

[[vk::binding(0, 2)]] Sampler2D opaqueSceneColorSourceTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D<float> opaqueDepthSourceTexture : register(t1, space2) : register(s1, space2);

// Downsamples opaque linear HDR scene color and reversed-Z D32_FLOAT depth bounds (.r = 2x2 max closest depth,
// .g = 2x2 min positive farthest solid depth) to half resolution in one MRT pass using 1 GatherRed + 1 bilinear
// tap on solid blocks (>5x less bandwidth) and 0 color taps on void sky blocks, with exact 4-tap fallback on edges.
[shader("fragment")]
OpaqueSceneDownsampleOutput fragmentMain(FullscreenTriangleVertexOutput input) {
    uint sourceDepthWidth = 1u;
    uint sourceDepthHeight = 1u;
    opaqueDepthSourceTexture.GetDimensions(sourceDepthWidth, sourceDepthHeight);
    const uint2 blockOrigin = uint2(max(input.clipPosition.xy, float2(0.0, 0.0))) * 2u;
    const uint2 maximumSourcePixel = uint2(max(sourceDepthWidth, 1u) - 1u, max(sourceDepthHeight, 1u) - 1u);
    const float2 inverseSourceSize =
        float2(1.0 / float(max(sourceDepthWidth, 1u)), 1.0 / float(max(sourceDepthHeight, 1u)));
    const float2 blockCenterCoordinate = (float2(blockOrigin) + float2(1.0, 1.0)) * inverseSourceSize;

    const float4 gatheredDepths = opaqueDepthSourceTexture.GatherRed(blockCenterCoordinate);
    const float closestDepth = max(max(gatheredDepths.x, gatheredDepths.y), max(gatheredDepths.z, gatheredDepths.w));
    const float minimumDepth = min(min(gatheredDepths.x, gatheredDepths.y), min(gatheredDepths.z, gatheredDepths.w));

    OpaqueSceneDownsampleOutput output;
    const float continuousLayerThreshold = max(minimumDepth * 1.05, minimumDepth + 1.0e-6);
    if (minimumDepth > 0.0 && closestDepth <= continuousLayerThreshold) {
        output.downsampledColor =
            float4(opaqueSceneColorSourceTexture.SampleLevel(blockCenterCoordinate, 0.0).rgb, 1.0);
        output.downsampledDepthBounds = float2(closestDepth, minimumDepth);
        return output;
    }
    if (closestDepth <= 0.0) {
        output.downsampledColor = float4(0.0, 0.0, 0.0, 1.0);
        output.downsampledDepthBounds = float2(0.0, 0.0);
        return output;
    }

    // Mixed solid/sky silhouette or foreground-rock-over-seabed discontinuity block: average strictly the farthest
    // solid layer so foreground rock silhouettes never bleed into underwater refraction copies.
    const float2 coordinate00 = (float2(min(blockOrigin, maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate10 =
        (float2(min(blockOrigin + uint2(1u, 0u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate01 =
        (float2(min(blockOrigin + uint2(0u, 1u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;
    const float2 coordinate11 =
        (float2(min(blockOrigin + uint2(1u, 1u), maximumSourcePixel)) + float2(0.5, 0.5)) * inverseSourceSize;

    // GatherRed quad layout: .w = (0,0), .z = (1,0), .x = (0,1), .y = (1,1).
    const float depth00 = gatheredDepths.w;
    const float depth10 = gatheredDepths.z;
    const float depth01 = gatheredDepths.x;
    const float depth11 = gatheredDepths.y;
    const float positiveDepth00 = depth00 > 0.0 ? depth00 : 2.0;
    const float positiveDepth10 = depth10 > 0.0 ? depth10 : 2.0;
    const float positiveDepth01 = depth01 > 0.0 ? depth01 : 2.0;
    const float positiveDepth11 = depth11 > 0.0 ? depth11 : 2.0;
    const float farthestSolidDepth =
        min(min(positiveDepth00, positiveDepth10), min(positiveDepth01, positiveDepth11));
    const float farthestLayerThreshold = max(farthestSolidDepth * 1.05, farthestSolidDepth + 1.0e-6);

    const float solidWeight00 = (depth00 > 0.0 && depth00 <= farthestLayerThreshold) ? 1.0 : 0.0;
    const float solidWeight10 = (depth10 > 0.0 && depth10 <= farthestLayerThreshold) ? 1.0 : 0.0;
    const float solidWeight01 = (depth01 > 0.0 && depth01 <= farthestLayerThreshold) ? 1.0 : 0.0;
    const float solidWeight11 = (depth11 > 0.0 && depth11 <= farthestLayerThreshold) ? 1.0 : 0.0;
    const float solidWeightSum = solidWeight00 + solidWeight10 + solidWeight01 + solidWeight11;
    const float3 solidColorSum =
        opaqueSceneColorSourceTexture.SampleLevel(coordinate00, 0.0).rgb * solidWeight00 +
        opaqueSceneColorSourceTexture.SampleLevel(coordinate10, 0.0).rgb * solidWeight10 +
        opaqueSceneColorSourceTexture.SampleLevel(coordinate01, 0.0).rgb * solidWeight01 +
        opaqueSceneColorSourceTexture.SampleLevel(coordinate11, 0.0).rgb * solidWeight11;

    output.downsampledColor =
        solidWeightSum > 0.0 ? float4(solidColorSum / solidWeightSum, 1.0) : float4(0.0, 0.0, 0.0, 1.0);
    output.downsampledDepthBounds = float2(closestDepth, farthestSolidDepth);
    return output;
}
