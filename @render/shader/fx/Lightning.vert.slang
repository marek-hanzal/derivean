import Common;

struct LightningSeg {
    float4 aAndWidth; // xyz = render-space start (m), w = half-width (m)
    float4 bAndGlow;  // xyz = render-space end (m),   w = HDR brightness scale
};

struct LightningVertUniforms {
    float4x4 viewProj;
    float4 eyeRender; // xyz = eye in render space (m), w = unused
    LightningSeg segs[112];
};

[[vk::binding(0, 1)]] ConstantBuffer<LightningVertUniforms> uBolt : register(b0, space1);

struct VSOut {
    float4 pos   : SV_Position;
    float2 uv    : TEXCOORD0;
    float  glow  : TEXCOORD1;
    float  dist  : TEXCOORD2;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint idx = vid / 6u;
    uint c = vid % 6u;
    static const float2 uvs[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0),
        float2(0.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    LightningSeg s = uBolt.segs[idx];
    float2 q = uvs[c];
    float3 a = s.aAndWidth.xyz;
    float3 b = s.bAndGlow.xyz;
    float3 world = lerp(a, b, q.x);

    float3 segDir = b - a;
    float segLen = length(segDir);
    float3 axis = (segLen > 1e-4) ? (segDir / segLen) : float3(0.0, 1.0, 0.0);
    float3 toEye = uBolt.eyeRender.xyz - world;
    float dist = max(length(toEye), 1.0);
    float3 viewDir = toEye / dist;
    float3 rawSide = cross(axis, viewDir);
    float3 fbSide = (abs(axis.y) < 0.9) ? cross(axis, float3(0.0, 1.0, 0.0)) : cross(axis, float3(1.0, 0.0, 0.0));
    float3 side = normalize((length(rawSide) > 1e-4) ? rawSide : fbSide);

    // Distance floor keeps thin forked branches legible several kilometres away without sub-pixel flicker.
    float halfW = max(s.aAndWidth.w, dist * 0.0014);
    float across = q.y * 2.0 - 1.0;
    // Slight endpoint extension heals miter gaps between adjacent fractal segments.
    float3 pos3 = world + axis * ((q.x - 0.5) * halfW * 0.7) + side * (across * halfW);

    VSOut o;
    o.pos = mul(uBolt.viewProj, float4(pos3, 1.0));
    o.uv = q;
    o.glow = s.bAndGlow.w;
    o.dist = dist;
    return o;
}
