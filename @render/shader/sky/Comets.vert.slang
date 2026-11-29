import Common;

struct CometRibbon {
    float4 originAndLen; // xyz = coma ENU dir, w = 0 for circular coma billboard, >0 for tail angular length (rad)
    float4 axisAndWidth; // xyz = tangent-plane tail ENU unit dir, w = angular half-width / coma radius (rad)
    float4 styleAndFlux; // rgb = tint, w = flux scale
};

struct CometVertUniforms {
    float4x4 viewProj;
    CometRibbon ribbons[24];
};

[[vk::binding(0, 1)]] ConstantBuffer<CometVertUniforms> uCom : register(b0, space1);

struct VSOut {
    float4 pos    : SV_Position;
    float4 style  : TEXCOORD0;
    float2 uv     : TEXCOORD1;
    float3 dir    : TEXCOORD2;
    float  isComa : TEXCOORD3;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint idx = vid / 6u;
    uint c = vid % 6u;
    static const float2 uvs[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(1.0, 1.0),
        float2(0.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0)
    };

    CometRibbon r = uCom.ribbons[idx];
    float2 q = uvs[c];
    float3 dir = normalize(r.originAndLen.xyz);

    float3 worldDir;
    bool coma = (r.originAndLen.w <= 0.0);
    if (coma) {
        // Isotropic circular coma billboard around `dir` (never collapses at opposition).
        float3 ref = (abs(dir.y) < 0.92) ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
        float3 t1 = normalize(cross(ref, dir));
        float3 t2 = cross(dir, t1);
        float2 p = q * 2.0 - 1.0;
        worldDir = normalize(dir + (t1 * p.x + t2 * p.y) * r.axisAndWidth.w);
    } else {
        // Tangent-plane tail ribbon extending slightly sunward (-0.12) so coma overlap has zero sharp edge.
        float along = lerp(-0.12, 1.0, q.x);
        float across = q.y * 2.0 - 1.0;
        float3 axis = normalize(r.axisAndWidth.xyz);
        float3 rawSide = cross(axis, dir);
        float3 fallback = cross((abs(dir.y) < 0.92) ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0), dir);
        float3 side = normalize((length(rawSide) > 1e-4) ? rawSide : fallback);
        float width = r.axisAndWidth.w * (0.35 + max(along, 0.0) * 1.35);
        worldDir = normalize(dir + axis * (along * r.originAndLen.w) + side * (across * width));
    }

    // Project sky direction at infinity (w = 0): exact z = 0 (reversed-Z infinity) with hardware frustum clipping.
    float4 clip = mul(uCom.viewProj, float4(worldDir, 0.0));
    VSOut o;
    o.pos = float4(clip.xy, 0.0, clip.w);
    o.style = r.styleAndFlux;
    o.uv = q;
    o.dir = worldDir;
    o.isComa = coma ? 1.0 : 0.0;
    return o;
}
