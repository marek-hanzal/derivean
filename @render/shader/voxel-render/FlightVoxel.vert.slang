#include "voxel-render/FlightProjection.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/VoxelCorner.slang"

[shader("vertex")]
FlightVoxelVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    FlightVoxelVaryings output;
    output.fromEye = projection.originFromEyeAndEdge.xyz +
                     voxelCorner(input, vertexOrdinal, projection.originFromEyeAndEdge.w);
    output.clipPosition = flightClip(output.fromEye);
    output.faceAndMaterial = input.faceAndMaterial;
    return output;
}
