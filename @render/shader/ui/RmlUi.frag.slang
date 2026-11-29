struct UiFragUniforms {
    float4 flags; // x = hasTexture [0/1]
};

[[vk::binding(0, 3)]] ConstantBuffer<UiFragUniforms> uUi : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D uiTex : register(t0, space2) : register(s0, space2);

struct VSOut {
    float4 pos : SV_Position;
    float4 col : TEXCOORD0;
    float2 uv  : TEXCOORD1;
};

[shader("fragment")]
float4 fsMain(VSOut i) : SV_Target {
    float4 tex = uUi.flags.x > 0.5 ? uiTex.Sample(i.uv) : float4(1.0, 1.0, 1.0, 1.0);
    return i.col * tex;
}
