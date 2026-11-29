import Common;
import CubeFace;

struct ShadowVertUniforms {
    float4x4 lightViewProj;
    float4 anchorAndScale; // xyz = batch origin (render space), w = horizontal edge m
    float4 extra;          // x = yEdge m, y = sphereRadius m, z = eyeX, w = eyeZ
};

[[vk::binding(0, 1)]] ConstantBuffer<ShadowVertUniforms> uSh;
[[vk::binding(0, 0)]] StructuredBuffer<uint4> bFaces;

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
    float3 world = uSh.anchorAndScale.xyz + f.corner * scale;
    o.pos = mul(uSh.lightViewProj, float4(world, 1.0));
    return o;
}
