import Common;

struct VSOut {
    float4 pos : SV_Position;
    float2 ndc : TEXCOORD0;
};

[shader("vertex")]
VSOut vsMain(uint vid : SV_VertexID) {
    VSOut o;
    float2 uv;
    fullscreenTriangle(vid, o.pos, uv);
    o.ndc = o.pos.xy;
    return o;
}
