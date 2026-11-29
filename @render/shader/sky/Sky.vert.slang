import Common;

struct SkyVertUniforms {
    float4x4 invViewProj;
};

[[vk::binding(0, 1)]] ConstantBuffer<SkyVertUniforms> uSkyV;

struct VSOut {
    float4 pos : SV_Position;
    float3 ray : TEXCOORD0;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    VSOut o;
    float2 uv;
    fullscreenTriangle(vid, o.pos, uv);
    // Reversed-Z far plane is z = 0; unproject ray direction in render space.
    float4 world = mul(uSkyV.invViewProj, float4(o.pos.xy, 0.0, 1.0));
    o.ray = world.xyz / max(abs(world.w), 1e-6);
    return o;
}
