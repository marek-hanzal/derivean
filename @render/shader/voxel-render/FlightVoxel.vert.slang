#include "voxel-render/FlightProjection.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/VoxelCorner.slang"

[shader("vertex")]
FlightVoxelVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    FlightVoxelVaryings output;
    // Add exact multiples of 0.125 m before applying the common fractional eye displacement.
    precise float3 lattice = projection.originFromEyeAndEdge.xyz +
                             voxelCorner(input, vertexOrdinal, projection.originFromEyeAndEdge.w);
    output.fromEye = lattice - projection.eyeFromLattice.xyz;
    output.clipPosition = flightClip(output.fromEye);
    output.faceAndMaterial = input.faceAndMaterial;
    return output;
}
