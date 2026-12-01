// 1:1 Slang port of GlobeMeshWgsl vertex projection (5x relief exaggeration on 3D globe + 2:1 equirectangular flat strip projection).
import Common;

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
    float4 weatherParams;
    float4 flatParams;
    float4 flatScale;
};

[[vk::binding(0, 1)]] ConstantBuffer<GlobeUniforms> u : register(b0, space1);

struct VSIn {
    float4 posElev  : TEXCOORD0; // xyz = unitPos, w = elev (m)
    float4 normWater: TEXCOORD1; // xyz = smoothN, w = water head or DryWaterLevel
    float4 colCrust : TEXCOORD2; // rgb = sRGB material albedo, w = crust (m)
    float4 diag     : TEXCOORD3; // x = slope, y = tpi, z = tempC (SST on ocean), w = precip
    float4 deformation : TEXCOORD4; // compression, extension, dominant shear (% / Myr), melt share
    float4 oceanFlow: TEXCOORD5; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
    float4 mapMeta  : TEXCOORD6; // x = lon (rad), y = lat (rad), z = 0, w = 0
};

struct VSOut {
    float4 clip     : SV_Position;
    float3 worldPos : TEXCOORD0;
    float3 unitDir  : TEXCOORD1;
    float3 smoothN  : TEXCOORD2;
    float4 colCrust : TEXCOORD3;
    float4 diag     : TEXCOORD4;
    float3 heightWater : TEXCOORD5; // x = bed elevation, y = water head times wet, z = wet [0/1]
    float4 oceanFlow   : TEXCOORD6; // x = curEast m/s, y = curNorth m/s, z = seaIce 0..1, w = upwelling m/day
    float4 deformation : TEXCOORD7; // compression, extension, dominant shear (% / Myr), melt share
    float2 mapCoord    : TEXCOORD8; // x = relLon from central meridian (rad), y = lat (rad)
};

[shader("vertex")]
VSOut vsMain(VSIn v) {
    float wet = v.normWater.w > -100000.0 ? 1.0 : 0.0; // DryWaterLevel
    float relElev = max(v.posElev.w, v.normWater.w) + 4000.0;
    float r = 1.0 + clamp(relElev / max(u.forward.w, 1000.0), -0.002, 0.0028) * 5.0;
    float3 pos = v.posElev.xyz * r;

    VSOut o;
    if (u.flatParams.x > 0.5) {
        float relLon = (v.mapMeta.x + u.flatParams.w) - u.flatParams.y;
        float relLat = v.mapMeta.y - u.flatParams.z;
        float ndcX = (relLon / PI) * u.flatScale.x;
        float ndcY = (relLat / (PI * 0.5)) * u.flatScale.y;
        o.clip = float4(ndcX, ndcY, 0.5, 1.0);
        o.mapCoord = float2(relLon, v.mapMeta.y);
    } else {
        o.clip = mul(u.viewProj, float4(pos, 1.0));
        o.mapCoord = float2(0.0, 0.0);
    }
    o.worldPos = pos;
    o.unitDir = v.posElev.xyz;
    o.smoothN = v.normWater.xyz;
    o.colCrust = v.colCrust;
    o.diag = v.diag;
    // Premultiply so dry samples do not pull the interpolated head down.
    o.heightWater = float3(v.posElev.w, v.normWater.w * wet, wet);
    o.deformation = v.deformation;
    o.oceanFlow = v.oceanFlow;
    return o;
}
