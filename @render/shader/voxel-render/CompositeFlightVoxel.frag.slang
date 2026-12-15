#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[[vk::binding(1, 2)]] Sampler2DShadow exteriorDepth : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2DShadow nextBoundary : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D firstInterface : register(t3, space2) : register(s3, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> depthComparison : register(b1, space3);

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    // A voxel displaced from the first surface cannot cross a second S01 interface.
    const float2 center = input.clipPosition.xy * depthComparison.xy;
    if (nextBoundary.SampleCmpLevelZero(center, input.clipPosition.z) < 0.5) {
        discard;
    }
    // S09b can displace an interface by one voxel diagonal. Compare the nearest possible
    // true interface against S01 without moving either rasterized depth or filling an absent face.
    const float distance = length(input.fromEye);
    const float forwardDistance = dot(-voxelLighting.towardCamera.xyz, input.fromEye);
    const float separation = distance - voxelLighting.towardCamera.w;
    if (separation > 0) {
        const float reference = depthComparison.z + depthComparison.w * distance / (forwardDistance * separation);
        if (exteriorDepth.SampleCmpLevelZero(center, saturate(reference)) < 0.5) {
            discard;
        }
    }
    // Keep an unobstructed native silhouette. If S01 has a crossing, a
    // displaced entry cannot stand in for an exit, even with no later hit.
    const float first = firstInterface.SampleLevel(center, 0).r;
    const float3 normal = voxelFaceNormal(input.faceAndMaterial & 7);
    if (first != 0 && (first > 0) != (dot(normal, input.fromEye) < 0)) {
        discard;
    }
    // If both boundaries are within reach, require a local physical witness.
    const float farthest = distance + voxelLighting.towardCamera.w;
    const float behind = depthComparison.z + depthComparison.w * distance / (forwardDistance * farthest);
    if (first != 0 && behind > 0) {
        const bool overlap = nextBoundary.SampleCmpLevelZero(center, behind) < 0.5;
        // A grazing native wall can precede its own surface by more than
        // a diagonal. Only a directly adjacent coplanar piece may bridge it.
        const bool grazing = exteriorDepth.SampleCmpLevelZero(center, behind) > 0.5;
        if (overlap || grazing) {
            const uint2 sources = decodeFlightSource(first);
            const uint slot = input.faceAndMaterial >> 3;
            if (!ownsVoxelInterface(slot, sources.x) && !(grazing && sources.y != sources.x &&
                                                          ownsVoxelInterface(slot, sources.y))) {
                discard;
            }
        }
    }
    return sampleVoxel(input.faceAndMaterial, -input.fromEye / distance);
}
