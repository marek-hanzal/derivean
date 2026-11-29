import Common;
import CubeFace;

#ifdef DERIVEAN_DXIL
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube : register(b0, space1);
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube;
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces;
#endif

struct VSOut {
    float4 pos       : SV_Position;
    float3 worldPos  : TEXCOORD0;
    float3 normal    : TEXCOORD1;
    float2 across    : TEXCOORD2;
    nointerpolation uint2 faceZW : TEXCOORD3;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    uint faceIdx = vid / 6u;
    uint cornerIdx = vid % 6u;
    uint4 raw = bFaces[faceIdx];
    UnpackedFace f = unpackFace(raw, cornerIdx);

    VSOut o;
    o.worldPos = float3(0.0);
    o.normal = f.normal;
    o.across = f.across;
    o.faceZW = raw.zw;

    if (!f.held) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        return o;
    }

    uint lvl = min(f.level, MAX_CUBE_LEVELS - 1u);
    LevelRow row = uCube.levels[lvl];
    float edge = uCube.scaleAndClip.x;
    float yEdge = uCube.scaleAndClip.y;
    float3 scale = float3(edge, yEdge, edge);

    float3 midWorld = uCube.anchorAndTime.xyz + f.middle * scale;
    float3 pad = scale * (f.halfSpan + 0.55);

    // Conservative LOD box culling: discard quads strictly outside own box or strictly inside finer level's box.
    float3 past = max(row.ownMinAndEdge.xyz - midWorld, midWorld - row.ownMaxAndPad.xyz) - pad;
    bool outsideOwn = max(max(past.x, past.y), past.z) > row.ownMaxAndPad.w;
    float3 within = min(midWorld - row.innerMinAndZero.xyz, row.innerMaxAndYEdge.xyz - midWorld) - pad;
    bool insideFiner = min(min(within.x, within.y), within.z) > 0.0;

    // Behind-camera culling.
    float midDrop = horizonDrop(midWorld, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    float midViewZ = mul(uCube.view, float4(midWorld.x, midWorld.y - midDrop, midWorld.z, 1.0)).z;
    bool behind = midViewZ > (length(pad) + 1.0);

    if (outsideOwn || insideFiner || behind) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        return o;
    }

    float3 world = uCube.anchorAndTime.xyz + f.corner * scale;
    float drop = horizonDrop(world, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    o.worldPos = world;
    o.pos = mul(uCube.viewProj, float4(world.x, world.y - drop, world.z, 1.0));
    return o;
}
