struct UiUniforms {
    float4x4 proj;
    float4 translateAndFlags; // xy = translation, z = hasTexture [0/1]
};

[[vk::binding(0, 1)]] ConstantBuffer<UiUniforms> uUi : register(b0, space1);

struct VSIn {
    [[vk::location(0)]] float2 pos : TEXCOORD0;
    [[vk::location(1)]] float4 col : TEXCOORD1;
    [[vk::location(2)]] float2 uv  : TEXCOORD2;
};

struct VSOut {
    float4 pos : SV_Position;
    float4 col : TEXCOORD0;
    float2 uv  : TEXCOORD1;
};

[shader("vertex")]
VSOut vsMain(VSIn i) {
    VSOut o;
    float2 p = i.pos + uUi.translateAndFlags.xy;
    o.pos = mul(uUi.proj, float4(p, 0.0, 1.0));
    o.col = i.col;
    o.uv = i.uv;
    return o;
}
