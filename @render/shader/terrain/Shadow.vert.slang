import Common;
import CubeFace;

struct ShadowVertUniforms {
    float4x4 lightViewProj;
    float4 anchorAndScale; // xyz = batch origin (render space), w = horizontal edge m
    float4 extra;          // x = yEdge m, y = sphereRadius m, z = eyeX, w = eyeZ
    LevelRow row;          // own & inner LOD box for this batch level (prevents coarse-over-fine shadow acne)
};

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<ShadowVertUniforms> uSh : register(b0, space1);
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<ShadowVertUniforms> uSh;
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces;
#endif

struct VSOut {
    float4 pos : SV_Position;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint faceIdx = vid / 6u;
    uint cornerIdx = vid % 6u;
    uint4 raw = bFaces[faceIdx];
    UnpackedFace f = unpackFace(raw, cornerIdx);

    VSOut o;
    if (!f.held) {
        o.pos = float4(2.0, 2.0, 2.0, 1.0);
        return o;
    }

    float3 scale = float3(uSh.anchorAndScale.w, uSh.extra.x, uSh.anchorAndScale.w);
    float3 midWorld = uSh.anchorAndScale.xyz + f.middle * scale;
    float3 pad = scale * (f.halfSpan + 0.55);
    float3 past = max(uSh.row.ownMinAndEdge.xyz - midWorld, midWorld - uSh.row.ownMaxAndPad.xyz) - pad;
    bool outsideOwn = max(max(past.x, past.y), past.z) > uSh.row.ownMaxAndPad.w;
    float3 within = min(midWorld - uSh.row.innerMinAndZero.xyz, uSh.row.innerMaxAndYEdge.xyz - midWorld) - pad;
    bool insideFiner = min(min(within.x, within.y), within.z) > 0.0;
    if (outsideOwn || insideFiner) {
        o.pos = float4(2.0, 2.0, 2.0, 1.0);
        return o;
    }

    float3 world = uSh.anchorAndScale.xyz + f.corner * scale;
    // Apply exact same spherical horizon drop as visible terrain so low-sun distant shadows align (DREV-045).
    float drop = horizonDropFrom(world.xz, uSh.extra.zw, uSh.extra.y);
    o.pos = mul(uSh.lightViewProj, float4(world.x, world.y - drop, world.z, 1.0));
    return o;
}
