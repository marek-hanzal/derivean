struct SurfaceInput {
    [[vk::location(0)]] float3 clipPosition : TEXCOORD0;
    [[vk::location(1)]] float4 displayColor : TEXCOORD1;
};

struct SurfaceOutput {
    float4 clipPosition : SV_Position;
    float4 displayColor : TEXCOORD0;
};

[shader("vertex")]
SurfaceOutput vertexMain(SurfaceInput input) {
    SurfaceOutput output;
    output.clipPosition = float4(input.clipPosition, 1.0);
    output.displayColor = input.displayColor;
    return output;
}
