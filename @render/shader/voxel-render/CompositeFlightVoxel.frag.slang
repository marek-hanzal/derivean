#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[[vk::binding(1, 2)]] Sampler2DShadow exteriorDepth : register(t1, space2) : register(s1, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> depthComparison : register(b1, space3);

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    // S09b can displace an interface by one voxel diagonal. Compare the nearest possible
    // true interface against S01 without moving either rasterized depth or filling an absent face.
    const float distance = length(input.fromEye);
    const float forwardDistance = dot(-voxelLighting.towardCamera.xyz, input.fromEye);
    const float separation = distance - voxelLighting.towardCamera.w;
    if (separation > 0) {
        const float reference = depthComparison.z + depthComparison.w * distance / (forwardDistance * separation);
        const float2 center = input.clipPosition.xy * depthComparison.xy;
        if (exteriorDepth.SampleCmpLevelZero(center, saturate(reference)) < 0.5) {
            discard;
        }
    }
    return sampleVoxel(input.faceAndMaterial, -input.fromEye / distance);
}
