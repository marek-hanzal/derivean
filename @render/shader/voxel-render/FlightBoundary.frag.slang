#include "voxel-render/FlightSurfaceVaryings.slang"

[[vk::binding(0, 2)]] Sampler2D firstInterface : register(t0, space2) : register(s0, space2);
[[vk::binding(0, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b0, space3);

[shader("fragment")]
float4 fragmentMain(FlightSurfaceVaryings input) : SV_Target {
    // The closed S01 exterior alternates entries and exits. Retain the nearest
    // opposite crossing, independent of how interpolated Z was rounded for D32.
    const float first = firstInterface.SampleLevel(input.clipPosition.xy * inverseTargetSize.xy, 0).r;
    if (first == 0 || (first > 0) == (dot(input.outward, input.fromEye) < 0)) {
        discard;
    }
    return 0;
}
