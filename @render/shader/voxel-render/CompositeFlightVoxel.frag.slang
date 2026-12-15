#include "voxel-render/FlightVoxelInterface.slang"

[[vk::binding(2, 2)]] Sampler2DShadow nextBoundary : register(t2, space2) : register(s2, space2);

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    const float2 center = input.clipPosition.xy * inverseTargetSize.xy;
    // The nearest opposite crossing in either representation bounds this layer.
    // A native step around a corner can lie far behind its physical entry plane.
    if (nextBoundary.SampleCmpLevelZero(center, input.clipPosition.z) < 0.5 ||
        !matchesFlightInterface(input, center, false)) {
        discard;
    }
    return sampleVoxel(input.faceAndMaterial, -input.fromEye / length(input.fromEye));
}
