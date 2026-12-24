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

// Downsamples opaque linear HDR scene color (hardware 2x2 bilinear box filter) and reversed-Z D32_FLOAT scene
// depth bounds (.r = 2x2 max closest foreground depth, .g = 2x2 min positive farthest solid depth) to half resolution
// in one MRT pass, avoiding a full-res color blit and preventing D3D12 CopyTextureRegion on ALLOW_DEPTH_STENCIL.
[shader("fragment")]
OpaqueSceneDownsampleOutput fragmentMain(OpaqueDepthCopyVertexOutput input) {
    uint sourceDepthWidth = 1u;
    uint sourceDepthHeight = 1u;
    opaqueDepthSourceTexture.GetDimensions(sourceDepthWidth, sourceDepthHeight);
    const float2 halfSourceTexel =
        float2(0.5 / float(max(sourceDepthWidth, 1u)), 0.5 / float(max(sourceDepthHeight, 1u)));
    const float depth00 = opaqueDepthSourceTexture.SampleLevel(
        opaqueDepthSourceSampler, input.textureCoordinate + float2(-halfSourceTexel.x, -halfSourceTexel.y), 0.0);
    const float depth10 = opaqueDepthSourceTexture.SampleLevel(
        opaqueDepthSourceSampler, input.textureCoordinate + float2( halfSourceTexel.x, -halfSourceTexel.y), 0.0);
    const float depth01 = opaqueDepthSourceTexture.SampleLevel(
        opaqueDepthSourceSampler, input.textureCoordinate + float2(-halfSourceTexel.x,  halfSourceTexel.y), 0.0);
    const float depth11 = opaqueDepthSourceTexture.SampleLevel(
        opaqueDepthSourceSampler, input.textureCoordinate + float2( halfSourceTexel.x,  halfSourceTexel.y), 0.0);
    const float closestDepth = max(max(depth00, depth10), max(depth01, depth11));
    const float positiveDepth00 = depth00 > 0.0 ? depth00 : 2.0;
    const float positiveDepth10 = depth10 > 0.0 ? depth10 : 2.0;
    const float positiveDepth01 = depth01 > 0.0 ? depth01 : 2.0;
    const float positiveDepth11 = depth11 > 0.0 ? depth11 : 2.0;
    const float farthestSolidDepth =
        closestDepth > 0.0 ? min(min(positiveDepth00, positiveDepth10), min(positiveDepth01, positiveDepth11)) : 0.0;

    OpaqueSceneDownsampleOutput output;
    output.downsampledColor = opaqueSceneColorSourceTexture.SampleLevel(input.textureCoordinate, 0.0);
    output.downsampledDepthBounds = float2(closestDepth, farthestSolidDepth);
    return output;
}
