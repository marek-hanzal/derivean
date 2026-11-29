import Common;
import VolcanicLava;

struct LavaTile {
    float4 floorAndRadius;
    float4 depthAndVelocity;
    float4 top;
    float4 surfaceTemperature;
    float4 interior;
};

struct LavaUniforms {
    float4x4 viewProj;
    float4 eyeAndRadius;
    float4 origin;
    float4 grainAndTime;
};

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<LavaUniforms> uLava : register(b0, space1);
[[vk::binding(0, 0)]] StructuredBuffer<LavaTile> tiles : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<LavaUniforms> uLava;
[[vk::binding(0, 0)]] StructuredBuffer<LavaTile> tiles;
#endif

struct VSOut {
    float4 pos : SV_Position;
    float3 position : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float3 grain : TEXCOORD2;
    float2 surfaceAndDepth : TEXCOORD3;
    nointerpolation float2 velocity : TEXCOORD4;
    nointerpolation float2 coreAndBase : TEXCOORD5;
};

static const uint SideCorners[6] = {0, 0, 1, 1, 0, 1};
static const bool SideSurface[6] = {true, false, true, true, false, false};

float interpolateCorner(float4 values, float2 f) {
    return lerp(lerp(values.x, values.y, f.x), lerp(values.z, values.w, f.x), f.y);
}

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID, uint instance : SV_InstanceID) {
    LavaTile tile = tiles[instance];
    bool upper = vid < 24u;
    uint edge = upper ? vid / 3u : (vid - 24u) / 6u;
    uint bank = uint(tile.interior.w);
    VSOut out = {};
    if (!upper && !lavaEdgeExposed(edge, bank, uint(tile.interior.z))) {
        out.pos = float4(2.0, 2.0, 0.0, 1.0);
        return out;
    }
    uint local = upper ? vid % 3u : (vid - 24u) % 6u;
    float thickness = tile.depthAndVelocity.x;
    uint end = upper ? (local == 1u ? 1u : 0u) : SideCorners[local];
    float2 foot = upper && local == 0u ? float2(0.0) : lavaBankPoint(edge + end, bank, thickness);
    float2 f = foot * 0.5 + 0.5;
    float halfEdge = tile.floorAndRadius.w;
    float top = interpolateCorner(tile.top, f);
    float depth = upper || SideSurface[local] ? 0.0 : 1.0;
    float y = top - depth * thickness;
    float3 p = uLava.origin.xyz + float3(tile.floorAndRadius.x + foot.x * halfEdge, y + 0.035,
                                        tile.floorAndRadius.z + foot.y * halfEdge);
    float slopeX = (tile.top.y + tile.top.w - tile.top.x - tile.top.z) / (4.0 * halfEdge);
    float slopeZ = (tile.top.z + tile.top.w - tile.top.x - tile.top.y) / (4.0 * halfEdge);

    out.position = p;
    out.normal = normalize(float3(-slopeX, 1.0, -slopeZ));
    if (!upper) {
        float2 segment = lavaBankPoint(edge + 1u, bank, thickness) - lavaBankPoint(edge, bank, thickness);
        out.normal = normalize(float3(segment.y, 0.0, -segment.x));
    }
    out.grain = p - uLava.origin.xyz + uLava.grainAndTime.xyz;
    out.surfaceAndDepth = float2(interpolateCorner(tile.surfaceTemperature, f), depth);
    out.velocity = tile.depthAndVelocity.yz;
    out.coreAndBase = tile.interior.xy;
    p.y -= horizonDrop(p, uLava.eyeAndRadius.xyz, uLava.eyeAndRadius.w);
    out.pos = mul(uLava.viewProj, float4(p, 1.0));
    return out;
}
