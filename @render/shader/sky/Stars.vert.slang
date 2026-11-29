import Common;
import Atmosphere;

struct StarVertUniforms {
    float4x4 viewProj;
    float4 viewportAndScale; // x = width, y = height, z = tanHalfFovY, w = pixelScale
    float4 j2000X;
    float4 j2000Y;
    float4 j2000Z;
    float4 planetDirMag[7];  // xyz = ENU unit dir, w = visual magnitude V (99 = inactive)
    float4 planetColor[7];   // rgb = B-V linear color, w = starCount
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

    uint starCount = uint(uStar.planetColor[0].w);
    float3 enu;
    float mag;
    float3 baseCol;
    float seed;
    bool isPlanet = starIdx >= starCount;
    if (isPlanet) {
        uint pIdx = min(starIdx - starCount, 6u);
        float4 pd = uStar.planetDirMag[pIdx];
        enu = normalize(pd.xyz);
        mag = pd.w;
        baseCol = uStar.planetColor[pIdx].rgb;
        seed = -1.0; // negative sentinel: planets shine steadily without scintillation
    } else {
        StarData s = stars[starIdx];
        float3 j = s.dirAndMag.xyz;
        enu = normalize(uStar.j2000X.xyz * j.x + uStar.j2000Y.xyz * j.y + uStar.j2000Z.xyz * j.z);
        mag = s.dirAndMag.w;
        baseCol = s.colorAndSeed.rgb;
        seed = s.colorAndSeed.w;
    }

    // Project onto infinite sky sphere (reversed-Z far depth = 0).
    float4 clip = mul(uStar.viewProj, float4(enu * 500.0, 1.0));
    VSOut o;
    o.dir = enu;
    o.quad = corners[cornerIdx];

    if (clip.w <= 0.0 || mag > 20.0) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        o.color = float4(0.0);
        return o;
    }

    // Visual flux from magnitude V (Venus V = -4.2, Sirius V = -1.46, faint naked-eye limit 6.5).
    float flux = min(pow(10.0, -0.36 * (mag - 1.8)), isPlanet ? 14.0 : 4.5);
    float sizePx = clamp(1.35 + max(0.0, (isPlanet ? 4.4 : 3.6) - mag) * 0.56, 1.3, isPlanet ? 6.2 : 4.2) * uStar.viewportAndScale.w;
    float2 ndc = clip.xy / clip.w;
    float2 offset = corners[cornerIdx] * (sizePx * 2.0 / uStar.viewportAndScale.xy);
    o.pos = float4(ndc + offset, 0.0, 1.0);
    o.color = float4(baseCol * flux, seed);
    return o;
}
