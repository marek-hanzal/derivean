import Common;

struct SkyVertUniforms {
    float4x4 invViewProj;
};

[[vk::binding(0, 1)]] ConstantBuffer<SkyVertUniforms> uSkyV : register(b0, space1);

struct VSOut {
    float4 pos : SV_Position;
    float3 ray : TEXCOORD0;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    VSOut o;
    float2 uv;
    fullscreenTriangle(vid, o.pos, uv);
    // Unproject on near plane (reversed-Z z = 1.0 -> non-zero w = 1/nearZ) for exact perspective ray direction.
    float4 world = mul(uSkyV.invViewProj, float4(o.pos.xy, 1.0, 1.0));
    o.ray = world.xyz / world.w;
    return o;
}
