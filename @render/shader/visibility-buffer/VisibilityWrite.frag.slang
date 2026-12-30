// Portable hardware visibility write fragment shader (Metal 3.0 + DXIL sm_6_2):
// writes packed (channelId << 29 | drawId, SV_PrimitiveID) into R32G32_UINT visibilityPayloadTexture.
struct VisibilityWriteFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
};

[shader("fragment")]
uint2 fragmentMain(VisibilityWriteFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    return uint2(input.packedChannelAndDrawHeader, primitiveIdentifier);
}
