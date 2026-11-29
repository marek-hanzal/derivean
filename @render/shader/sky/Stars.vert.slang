import Common;
import Atmosphere;

struct StarVertUniforms {
    float4x4 viewProj;
    float4 viewportAndScale; // x = width, y = height, z = tanHalfFovY, w = pixelScale
    float4 j2000X;
    float4 j2000Y;
    float4 j2000Z;
};

struct StarData {
    float4 dirAndMag;    // xyz = J2000 unit dir, w = visual magnitude V
    float4 colorAndSeed; // rgb = B-V linear color, w = scintillation phase
};

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<StarVertUniforms> uStar : register(b0, space1);
[[vk::binding(0, 0)]] StructuredBuffer<StarData> stars : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<StarVertUniforms> uStar;
[[vk::binding(0, 0)]] StructuredBuffer<StarData> stars;
#endif

struct VSOut {
    float4 pos   : SV_Position;
    float4 color : TEXCOORD0;
    float2 quad  : TEXCOORD1;
    float3 dir   : TEXCOORD2;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint starIdx = vid / 6u;
    uint cornerIdx = vid % 6u;
    static const float2 corners[6] = {
        float2(-1.0, -1.0), float2( 1.0, -1.0), float2( 1.0,  1.0),
        float2(-1.0, -1.0), float2( 1.0,  1.0), float2(-1.0,  1.0)
    };

    StarData s = stars[starIdx];
    float3 j = s.dirAndMag.xyz;
    float3 enu = normalize(uStar.j2000X.xyz * j.x + uStar.j2000Y.xyz * j.y + uStar.j2000Z.xyz * j.z);

    // Project onto infinite sky sphere (reversed-Z far depth = 0).
    float4 clip = mul(uStar.viewProj, float4(enu * 500.0, 1.0));
    VSOut o;
    o.dir = enu;
    o.quad = corners[cornerIdx];

    if (clip.w <= 0.0) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        o.color = float4(0.0);
        return o;
    }

    // Visual flux from magnitude V (Sirius V = -1.46 -> bright; mag 6.5 -> faint naked-eye limit).
    float mag = s.dirAndMag.w;
    float flux = min(pow(10.0, -0.36 * (mag - 1.8)), 4.5);
    float sizePx = clamp(1.35 + max(0.0, 3.6 - mag) * 0.52, 1.3, 4.2) * uStar.viewportAndScale.w;
    float2 ndc = clip.xy / clip.w;
    float2 offset = corners[cornerIdx] * (sizePx * 2.0 / uStar.viewportAndScale.xy);
    o.pos = float4(ndc + offset, 0.0, 1.0);
    o.color = float4(s.colorAndSeed.rgb * flux, s.colorAndSeed.w);
    return o;
}
