#include "voxel-render/ProjectFlightVoxel.slang"

[shader("vertex")]
FlightVoxelVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    return projectFlightVoxel(input, vertexOrdinal);
}
