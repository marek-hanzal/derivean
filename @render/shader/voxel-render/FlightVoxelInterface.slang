#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[[vk::binding(1, 2)]] Sampler2D firstInterface : register(t1, space2) : register(s1, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b1, space3);

// Test the same layer on both sides of the native crossing. A wall from a
// different source must neither hide the entrance nor draw over it.
bool matchesFlightInterface(FlightVoxelVaryings input, float2 center, bool opposite) {
    const float first = firstInterface.SampleLevel(center, 0).r;
    if (first == 0) {
        return !opposite; // An unobstructed native silhouette.
    }
    const float3 normal = voxelFaceNormal(input.faceAndMaterial & 7);
    const bool entering = dot(normal, input.fromEye) < 0;
    const bool sameOrientation = (first > 0) == entering;
    if (sameOrientation == opposite) {
        return false;
    }
    const uint2 sources = decodeFlightSource(first);
    const uint slot = input.faceAndMaterial >> 3;
    return ownsVoxelInterface(slot, sources.x) ||
           (sources.y != sources.x && ownsVoxelInterface(slot, sources.y));
}
