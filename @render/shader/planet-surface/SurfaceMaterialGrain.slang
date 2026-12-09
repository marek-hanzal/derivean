#pragma once

// Integer lattice hash from ancient/original's Common.slang. See rendering credits.
float surfaceGrainHash(int3 cell) {
    const uint3 coordinates = asuint(cell);
    uint hash = coordinates.x * 374761393u + coordinates.y * 668265263u + coordinates.z * 2147483647u;
    hash = (hash ^ (hash >> 13u)) * 1274126177u;
    return float(hash ^ (hash >> 16u)) * (1.0 / 4294967296.0);
}

float surfaceVoxelGrainGain(float3 relativeMeters, int4 voxelAnchor) {
    const int voxelsPerMeter = voxelAnchor.w;
    const float3 voxelCoordinates = relativeMeters * float(voxelsPerMeter);
    const float footprint = max(length(ddx(voxelCoordinates)), length(ddy(voxelCoordinates)));
    // Suppress unresolved cells before they can flicker as the camera moves.
    const float voxelWeight = 1.0 - smoothstep(0.35, 0.80, footprint);
    if (voxelWeight <= 0.0) return 1.0;

    const int3 voxel = voxelAnchor.xyz * voxelsPerMeter + int3(floor(voxelCoordinates));
    const float voxelTone = surfaceGrainHash(voxel) - 0.5;
    const float speckWeight = 1.0 - smoothstep(0.35, 0.80, footprint * 4.0);
    float speckTone = 0.0;
    if (speckWeight > 0.0) {
        const int3 speckWithinVoxel = int3(frac(voxelCoordinates) * 4.0);
        const int3 speck = voxel * 4 + speckWithinVoxel;
        speckTone = surfaceGrainHash(speck + int3(19, 3, 11)) - 0.5;
    }
    return 1.0 + 0.18 * voxelTone * voxelWeight + 0.07 * speckTone * speckWeight;
}
