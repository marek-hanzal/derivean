// Strict 128x128 physical tile clipping fragment shader for Virtual Shadow Maps: discards any fragment falling
// outside its assigned physical tile bounds so neighboring cached tiles in the 4096x4096 atlas are never corrupted.
struct RenderVirtualShadowPageFragmentInput {
    float4 clipPosition : SV_Position;
    nointerpolation float4 tilePixelBounds : TEXCOORD0;
};

[shader("fragment")]
void fragmentMain(RenderVirtualShadowPageFragmentInput input) {
    if (input.clipPosition.x < input.tilePixelBounds.x || input.clipPosition.x >= input.tilePixelBounds.z ||
        input.clipPosition.y < input.tilePixelBounds.y || input.clipPosition.y >= input.tilePixelBounds.w) {
        discard;
    }
}
