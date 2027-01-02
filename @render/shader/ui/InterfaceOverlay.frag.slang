struct InterfaceFragmentUniforms {
    float4 flags;
};

[[vk::binding(0, 3)]] ConstantBuffer<InterfaceFragmentUniforms> interfaceFragmentUniforms : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D interfaceTexture : register(t0, space2) : register(s0, space2);

struct InterfaceVertexOutput {
    float4 clipPosition : SV_Position;
    float4 vertexColor : TEXCOORD0;
    float2 textureCoordinate : TEXCOORD1;
};

[shader("fragment")]
float4 fragmentMain(InterfaceVertexOutput input) : SV_Target {
    const bool sampleTexture = (interfaceFragmentUniforms.flags.x > 0.5) && (input.textureCoordinate.x > -1.0e4);
    const float4 sampledTexel =
        sampleTexture ? interfaceTexture.Sample(input.textureCoordinate) : float4(1.0, 1.0, 1.0, 1.0);
    return input.vertexColor * sampledTexel;
}
