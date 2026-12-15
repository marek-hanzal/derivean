#pragma once

// Select the two tangent coordinates in units of one voxel.
float2 readSurfaceFaceCoordinates(float3 voxelCoordinates, uint faceAxis) {
    return faceAxis == 0u ? voxelCoordinates.zy :
        faceAxis == 1u ? voxelCoordinates.xz : voxelCoordinates.xy;
}
