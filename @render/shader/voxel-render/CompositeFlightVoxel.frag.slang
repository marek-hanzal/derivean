#include "voxel-render/FlightInterface.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[[vk::binding(1, 2)]] Sampler2D firstInterface : register(t1, space2) : register(s1, space2);
[[vk::binding(1, 3)]] ConstantBuffer<float4> inverseTargetSize : register(b1, space3);

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    const float first = firstInterface.SampleLevel(input.clipPosition.xy * inverseTargetSize.xy, 0).r;
    if (first != 0) {
        const uint2 sources = decodeFlightSource(first);
        const uint slot = input.faceAndMaterial >> 3;
        if (!ownsVoxelInterface(slot, sources.x) &&
            (sources.y == sources.x || !ownsVoxelInterface(slot, sources.y))) {
            discard;
        }
        // Keep the depth of an opposite crossing. It blocks every later step
        // of this layer, but leaves the physical surface to supply the color.
        const float3 normal = voxelFaceNormal(input.faceAndMaterial & 7);
        if ((first > 0) != (dot(normal, input.fromEye) < 0)) {
            return 0;
        }
    }
    return sampleVoxel(input.faceAndMaterial, -input.fromEye / length(input.fromEye), input.fromEye);
}
