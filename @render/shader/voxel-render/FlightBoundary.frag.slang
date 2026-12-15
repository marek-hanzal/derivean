#include "voxel-render/FlightSurfaceVaryings.slang"

[[vk::binding(0, 2)]] Sampler2D firstInterface : register(t0, space2) : register(s0, space2);
[[vk::binding(0, 3)]] ConstantBuffer<float4> boundaryParameters : register(b0, space3);

[shader("fragment")]
float fragmentMain(FlightSurfaceVaryings input) : SV_Depth {
    const float first = firstInterface.SampleLevel(input.clipPosition.xy * boundaryParameters.xy, 0).r;
    if (first == 0) {
        discard;
    }
    const float signedDistance = dot(input.outward, input.fromEye);
    if ((first > 0) != (signedDistance < 0)) {
        return input.clipPosition.z;
    }
    // A clipped entry can share its point with a step on the far face of the same volume.
    // Bound the offset perpendicular to the first plane, preserving long grazing rays.
    // Along this ray, increasing the normal offset by one diagonal multiplies
    // (z - slope) by distance / (distance + diagonal). See docs/voxel-render.md.
    const float distance = abs(signedDistance);
    const float diagonal = boundaryParameters.z;
    const float slope = boundaryParameters.w;
    return max(0.0, slope + (input.clipPosition.z - slope) * (distance / (distance + diagonal)));
}
