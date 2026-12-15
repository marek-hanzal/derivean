#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/SampleVoxel.slang"

[shader("fragment")]
float4 fragmentMain(FlightVoxelVaryings input) : SV_Target {
    return sampleVoxel(input.faceAndMaterial, normalize(-input.fromEye), input.fromEye);
}
