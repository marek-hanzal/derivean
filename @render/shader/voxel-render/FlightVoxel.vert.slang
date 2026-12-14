#include "voxel-render/FlightProjection.slang"
#include "voxel-render/FlightVoxelVaryings.slang"
#include "voxel-render/VoxelCorner.slang"

[shader("vertex")]
FlightVoxelVaryings vertexMain(VoxelFaceInstance input, uint vertexOrdinal : SV_VertexID) {
    FlightVoxelVaryings output;
    // The sum is an exact lattice corner. Make the grid operation explicit so fast
    // floating-point reassociation cannot fold the small remainder into the page offset.
    const float edge = projection.originFromEyeAndEdge.w;
    const float3 corner = projection.originFromEyeAndEdge.xyz + voxelCorner(input, vertexOrdinal, edge);
    const float3 lattice = round(corner / edge);
    output.fromEye = lattice * edge - projection.eyeFromLattice.xyz;
    output.clipPosition = flightClip(output.fromEye);
    output.faceAndMaterial = input.faceAndMaterial;
    return output;
}
