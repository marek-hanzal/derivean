// Lightweight shaded vertex pipeline for aimed voxel target highlight, particles (sand/water/foam), and Jolt falling debris.
import Common;

struct OverlayUniforms {
    float4x4 viewProj;
    float4 eyeAndRadius; // xyz = eyeRender, w = sphereRadius
};

[[vk::binding(0, 1)]] ConstantBuffer<OverlayUniforms> uOv : register(b0, space1);

struct VSIn {
    float3 pos    : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float4 color  : TEXCOORD2; // rgb = linear albedo/glow, a = alpha (negative = unlit wireframe/glow)
};

struct VSOut {
    float4 clip     : SV_Position;
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    float4 color    : TEXCOORD2;
};

[shader("vertex")]
VSOut vsMain(VSIn v) {
    float drop = horizonDrop(v.pos, uOv.eyeAndRadius.xyz, uOv.eyeAndRadius.w);
    VSOut o;
    o.clip = mul(uOv.viewProj, float4(v.pos.x, v.pos.y - drop, v.pos.z, 1.0));
    o.worldPos = v.pos;
    o.normal = v.normal;
    o.color = v.color;
    return o;
}
