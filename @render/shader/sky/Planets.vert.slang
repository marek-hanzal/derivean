import Common;

struct PlanetData {
    float4 dirAndMag;    // xyz = ENU unit dir, w = visual magnitude V
    float4 colorAndSize; // rgb = linear B-V color * flux, w = pixel radius
};

struct PlanetVertUniforms {
    float4x4 viewProj;
    float4 viewportAndScale; // x = width, y = height, z = tanHalfFovY, w = pixelScale
    PlanetData planets[8];
};

[[vk::binding(0, 1)]] ConstantBuffer<PlanetVertUniforms> uPlan : register(b0, space1);

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0; // rgb = hdr color, a = visual magnitude V
    float2 quad  : TEXCOORD1;
    float3 dir   : TEXCOORD2;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint idx = vid / 6u;
    uint c = vid % 6u;
    static const float2 corners[6] = {
        float2(-1.0, -1.0), float2( 1.0, -1.0), float2( 1.0,  1.0),
        float2(-1.0, -1.0), float2( 1.0,  1.0), float2(-1.0,  1.0)
    };

    PlanetData p = uPlan.planets[idx];
    float3 enu = normalize(p.dirAndMag.xyz);
    float4 clip = mul(uPlan.viewProj, float4(enu * 500.0, 1.0));

    VSOut o;
    o.dir = enu;
    o.quad = corners[c];
    if (clip.w <= 0.0) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        o.color = float4(0.0);
        return o;
    }

    float sizePx = p.colorAndSize.w * uPlan.viewportAndScale.w;
    float2 ndc = clip.xy / clip.w;
    float2 offset = corners[c] * (sizePx * 2.0 / uPlan.viewportAndScale.xy);
    o.pos = float4(ndc + offset, 0.0, 1.0);
    o.color = float4(p.colorAndSize.rgb, p.dirAndMag.w);
    return o;
}
