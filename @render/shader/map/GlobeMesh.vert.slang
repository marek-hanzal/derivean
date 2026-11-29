// 1:1 Slang port of GlobeMeshWgsl vertex projection (5x relief exaggeration on subdivided icosahedral mesh).
struct GlobeUniforms {
    float4x4 viewProj;
    float4 eye;
    float4 sun;
    float4 right;
    float4 up;
    float4 forward;
    float4 j2000X;
    float4 j2000Y;
    float4 j2000Z;
    float4 auroraDipole;
    float4 auroraParams;
    float4 inspectParams;
    float4 playerEcef;
};

[[vk::binding(0, 1)]] ConstantBuffer<GlobeUniforms> u : register(b0, space1);

struct VSIn {
    float4 posElev  : TEXCOORD0; // xyz = unitPos, w = elev (m)
    float4 normOcean: TEXCOORD1; // xyz = smoothN, w = ocean [0/1]
    float4 colCrust : TEXCOORD2; // rgb = linear biome albedo, w = crust (m)
    float4 diag     : TEXCOORD3; // x = slope, y = tpi, z = tempC (SST on ocean), w = precip
    float4 plate    : TEXCOORD4; // x = plateDist, y = plateKind, zw = unused
    float4 oceanFlow: TEXCOORD5; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
};

struct VSOut {
    float4 clip     : SV_Position;
    float3 worldPos : TEXCOORD0;
    float3 unitDir  : TEXCOORD1;
    float3 smoothN  : TEXCOORD2;
    float4 colCrust : TEXCOORD3;
    float4 diag     : TEXCOORD4;
    float4 plateEO  : TEXCOORD5; // x = plateDist, y = plateKind, z = elev, w = ocean
    float4 oceanFlow: TEXCOORD6; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
};

[shader("vertex")]
VSOut vsMain(VSIn v) {
    bool isHadean = u.up.w > 0.5;
    bool isSea = v.normOcean.w > 0.5;
    float relElev = isHadean ? (v.posElev.w + 4000.0) : (isSea ? 0.0 : (v.posElev.w - u.sun.w));
    float r = 1.0 + clamp(relElev / max(u.forward.w, 1000.0), -0.002, 0.0028) * 5.0;
    float3 pos = v.posElev.xyz * r;

    VSOut o;
    o.clip = mul(u.viewProj, float4(pos, 1.0));
    o.worldPos = pos;
    o.unitDir = v.posElev.xyz;
    o.smoothN = v.normOcean.xyz;
    o.colCrust = v.colCrust;
    o.diag = v.diag;
    o.plateEO = float4(v.plate.x, v.plate.y, v.posElev.w, v.normOcean.w);
    o.oceanFlow = v.oceanFlow;
    return o;
}
