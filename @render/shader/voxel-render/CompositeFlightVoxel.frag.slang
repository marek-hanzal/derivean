#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[[vk::binding(1, 2)]] Sampler2DShadow nextBoundary : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D firstInterface : register(t2, space2) : register(s2, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b1, space3);

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    // A voxel displaced from the first surface cannot cross a second S01 interface.
    const float2 center = input.clipPosition.xy * inverseTargetSize.xy;
    if (nextBoundary.SampleCmpLevelZero(center, input.clipPosition.z) < 0.5) {
        discard;
    }
    // A subvoxel normal offset can span many voxel diagonals along a grazing
    // ray. Identify the crossing by physical membership, never by that offset.
    const float distance = length(input.fromEye);
    // Keep an unobstructed native silhouette. If S01 has a crossing, a
    // displaced entry cannot stand in for an exit, even with no later hit.
    const float first = firstInterface.SampleLevel(center, 0).r;
    const float3 normal = voxelFaceNormal(input.faceAndMaterial & 7);
    if (first != 0) {
        if ((first > 0) != (dot(normal, input.fromEye) < 0)) {
            discard;
        }
        // Depth and polarity alone cannot identify a wall advanced in front of a
        // detached sheet. Require the visible source or its proven coplanar neighbour.
        const uint2 sources = decodeFlightSource(first);
        const uint slot = input.faceAndMaterial >> 3;
        if (!ownsVoxelInterface(slot, sources.x) &&
            (sources.y == sources.x || !ownsVoxelInterface(slot, sources.y))) {
            discard;
        }
    }
    return sampleVoxel(input.faceAndMaterial, -input.fromEye / distance);
}
