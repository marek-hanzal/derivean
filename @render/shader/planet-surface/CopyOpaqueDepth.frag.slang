struct OpaqueDepthCopyVertexOutput {
    float4 clipPosition : SV_Position;
    float2 textureCoordinate : TEXCOORD0;
};

struct OpaqueSceneDownsampleOutput {
    float4 downsampledColor : SV_Target0;
    float downsampledDepth : SV_Target1;
};

[[vk::binding(0, 2)]] Sampler2D opaqueSceneColorSourceTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D opaqueDepthSourceTexture : register(t1, space2) : register(s1, space2);

// Downsamples opaque linear HDR scene color (hardware 2x2 bilinear box filter) and reversed-Z D32_FLOAT scene
// depth (conservative 2x2 max = closest foreground depth) to half resolution in one MRT pass, avoiding a full-res
// color blit and preventing D3D12 CopyTextureRegion on ALLOW_DEPTH_STENCIL resources.
[shader("fragment")]
OpaqueSceneDownsampleOutput fragmentMain(OpaqueDepthCopyVertexOutput input) {
    uint sourceDepthWidth = 1u;
    uint sourceDepthHeight = 1u;
    opaqueDepthSourceTexture.GetDimensions(sourceDepthWidth, sourceDepthHeight);
    const float2 halfSourceTexel =
        float2(0.5 / float(max(sourceDepthWidth, 1u)), 0.5 / float(max(sourceDepthHeight, 1u)));
    const float depth00 =
        opaqueDepthSourceTexture.SampleLevel(input.textureCoordinate + float2(-halfSourceTexel.x, -halfSourceTexel.y), 0.0).r;
    const float depth10 =
        opaqueDepthSourceTexture.SampleLevel(input.textureCoordinate + float2( halfSourceTexel.x, -halfSourceTexel.y), 0.0).r;
    const float depth01 =
        opaqueDepthSourceTexture.SampleLevel(input.textureCoordinate + float2(-halfSourceTexel.x,  halfSourceTexel.y), 0.0).r;
    const float depth11 =
        opaqueDepthSourceTexture.SampleLevel(input.textureCoordinate + float2( halfSourceTexel.x,  halfSourceTexel.y), 0.0).r;

    OpaqueSceneDownsampleOutput output;
    output.downsampledColor = opaqueSceneColorSourceTexture.SampleLevel(input.textureCoordinate, 0.0);
    output.downsampledDepth = max(max(depth00, depth10), max(depth01, depth11));
    return output;
}
