#include "voxel-render/SampleVoxel.slang"

[shader("fragment")]
float4 fragmentMain(VoxelPassVaryings input) : SV_Target {
    return sampleVoxel(input.faceAndMaterial, voxelLighting.towardCamera.xyz, input.positionMeters);
}
