import Common;

struct MeteorStreak {
    float4 startAndWidth; // xyz = wake start ENU dir, w = angular half-width (rad)
    float4 endAndGain;    // xyz = head ENU dir, w = visual HDR gain
    float4 colorAndHead;  // rgb = emission tint, w = head hotness multiplier
};

struct MeteorVertUniforms {
    float4x4 viewProj;
    MeteorStreak streaks[32];
};

[[vk::binding(0, 1)]] ConstantBuffer<MeteorVertUniforms> uMet : register(b0, space1);

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0; // rgb = hdr color, a = head boost
    float2 uv    : TEXCOORD1;
    float3 dir   : TEXCOORD2;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint idx = vid / 6u;
    uint c = vid % 6u;
    static const float2 uvs[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0),
        float2(0.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    MeteorStreak s = uMet.streaks[idx];
    float2 q = uvs[c];
    float3 p0 = normalize(s.startAndWidth.xyz);
    float3 p1 = normalize(s.endAndGain.xyz);
    float3 mid = normalize(lerp(p0, p1, q.x));

    float3 seg = p1 - p0;
    float segLen = length(seg);
    float3 axis = (segLen > 1e-5) ? (seg / segLen) : float3(0.0, 1.0, 0.0);
    float3 rawSide = cross(axis, mid);
    float3 fallback = cross((abs(mid.y) < 0.92) ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0), mid);
    float3 side = normalize((length(rawSide) > 1e-4) ? rawSide : fallback);

    // Taper width from thin ionized wake (u=0) to glowing ablation head (u=1).
    float across = q.y * 2.0 - 1.0;
    float width = s.startAndWidth.w * (0.28 + 0.95 * q.x);
    float3 worldDir = normalize(mid + side * (across * width));

    // Project sky direction at infinity (w = 0): exact reversed-Z depth 0.0 with hardware frustum clipping.
    float4 clip = mul(uMet.viewProj, float4(worldDir, 0.0));
    VSOut o;
    o.pos = float4(clip.xy, 0.0, clip.w);
    o.uv = q;
    o.dir = worldDir;
    o.color = float4(s.colorAndHead.rgb * s.endAndGain.w, s.colorAndHead.w);
    return o;
}
