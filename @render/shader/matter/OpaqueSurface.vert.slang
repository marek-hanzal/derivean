#include "matter/OpaqueSurfaceVaryings.slang"

struct SurfaceInput {
    [[vk::location(0)]] float3 clipPosition : TEXCOORD0;
    [[vk::location(1)]] float4 displayColor : TEXCOORD1;
};

[shader("vertex")]
OpaqueSurfaceVaryings vertexMain(SurfaceInput input) {
    OpaqueSurfaceVaryings output;
    output.clipPosition = float4(input.clipPosition, 1.0);
    output.displayColor = input.displayColor;
    return output;
}
