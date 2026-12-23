struct OpaqueDepthCopyVertexOutput {
    float4 clipPosition : SV_Position;
    float2 textureCoordinate : TEXCOORD0;
};

#ifdef DERIVEAN_DXIL
Sampler2D opaqueDepthSourceTexture : register(t0, space2) : register(s0, space2);
#else
[[vk::binding(0, 2)]] Sampler2D opaqueDepthSourceTexture;
#endif

// Copies reversed-Z D32_FLOAT scene depth into an R32_FLOAT sampled texture via a render pass so
// D3D12 never issues CopyTextureRegion on an ALLOW_DEPTH_STENCIL resource.
[shader("fragment")]
float fragmentMain(OpaqueDepthCopyVertexOutput input) : SV_Target {
    return opaqueDepthSourceTexture.SampleLevel(input.textureCoordinate, 0.0).r;
}
