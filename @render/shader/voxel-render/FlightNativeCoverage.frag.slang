#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightSurfaceColor.slang"

[[vk::binding(0, 2)]] Sampler2D firstInterface : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2DShadow nativeDepth : register(t1, space2) : register(s1, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> offsetAndInverseSize : register(b1, space3);

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    const float2 pixel = floor(input.clipPosition.xy * 0.25) + offsetAndInverseSize.xy + 0.5;
    const float2 center = pixel * offsetAndInverseSize.zw;
    const float first = firstInterface.SampleLevel(center, 0).r;
    const uint2 sources = decodeFlightSource(first);
    const bool same = first != 0 && (any(sources == (input.sourcePair & 0x3fffu)) ||
                                     sources.x == (input.sourcePair >> 14));
    // Keep every sample for a rejected voxel. Only a strictly nearer, distinct
    // surface can replace a fraction of a winning voxel in the final resolve.
    const bool foreground = !same && nativeDepth.SampleCmpLevelZero(center, input.clipPosition.z) > 0.5;
    return float4(surfaceDisplayColor(input, normalize(-input.fromEye)), foreground ? 1.0 : -1.0);
}
