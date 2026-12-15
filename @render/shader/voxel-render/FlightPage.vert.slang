#include "voxel-render/ProjectFlightVoxel.slang"

[shader("vertex")]
FlightVoxelVaryings vertexMain([[vk::location(0)]] uint word : TEXCOORD0, uint vertexOrdinal : SV_VertexID) {
    // All six-bit offsets and the 0.125 m lattice are exact in binary32.
    VoxelFaceInstance input;
    input.lowerCornerMeters = float3(word & 63, (word >> 6) & 63, (word >> 12) & 63) * projection.originFromEyeAndEdge.w;
    input.faceAndMaterial = word >> 18;
    return projectFlightVoxel(input, vertexOrdinal);
}
