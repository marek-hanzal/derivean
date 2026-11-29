import Common;
import CubeFace;

[[vk::binding(0, 1)]] ConstantBuffer<CubeUniforms> uCube;
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces;

struct VSOut {
    float4 pos      : SV_Position;
    float3 worldPos : TEXCOORD0;
    float3 normal   : TEXCOORD1;
    nointerpolation uint2 faceZW : TEXCOORD2;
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
    o.faceZW = raw.zw;

    if (!f.held) {
        o.pos = float4(2.0, 2.0, 0.0, 1.0);
        return o;
    }

    float3 scale = float3(uCube.scaleAndClip.x, uCube.scaleAndClip.y, uCube.scaleAndClip.x);
    float3 world = uCube.anchorAndTime.xyz + f.corner * scale;
    float drop = horizonDrop(world, uCube.eyeAndRadius.xyz, uCube.eyeAndRadius.w);
    o.worldPos = world;
    o.pos = mul(uCube.viewProj, float4(world.x, world.y - drop, world.z, 1.0));
    return o;
}
