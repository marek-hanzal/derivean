import Common;

struct FogVertUniforms {
    float4x4 invViewProj;
};

[[vk::binding(0, 1)]] ConstantBuffer<FogVertUniforms> uFogV;

struct VSOut {
    float4 pos : SV_Position;
    float2 uv  : TEXCOORD0;
    float3 ray : TEXCOORD1;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    VSOut o;
    fullscreenTriangle(vid, o.pos, o.uv);
    float4 w = mul(uFogV.invViewProj, float4(o.pos.xy, 0.0, 1.0));
    o.ray = w.xyz / max(abs(w.w), 1e-6);
    return o;
}
