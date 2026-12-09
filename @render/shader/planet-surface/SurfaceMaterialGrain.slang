#pragma once

// Integer lattice hash from ancient/original's Common.slang. See rendering credits.
float surfaceGrainHash(uint3 cell) {
    uint hash = cell.x * 374761393u + cell.y * 668265263u + cell.z * 2147483647u;
    hash = (hash ^ (hash >> 13u)) * 1274126177u;
    return float(hash ^ (hash >> 16u)) * (1.0 / 4294967296.0);
}

float surfaceGrainWeight(float pixelFootprint) {
    // Suppress unresolved cells before they can flicker as the camera moves.
    return 1.0 - smoothstep(0.35, 0.80, pixelFootprint);
}

float surfaceVoxelGain(float3 voxelCoordinates, uint2 originCells, bool wall) {
    const uint texelsPerVoxel = 8u;
    const float footprint = max(length(ddx(voxelCoordinates)), length(ddy(voxelCoordinates)));
    const float cellWeight = surfaceGrainWeight(footprint);
    if (cellWeight <= 0.0) return 1.0;

    const uint3 cell = asuint(int3(floor(voxelCoordinates))) + uint3(originCells.x, 0u, originCells.y);
    const uint3 cellToneKey = uint3(cell.x, cell.z, wall ? cell.y : 0u);
    const float cellContrast = wall ? 0.08 : 0.18;
    const float cellTone = cellContrast * (surfaceGrainHash(cellToneKey) - 0.5) * cellWeight;
    const float texelWeight = surfaceGrainWeight(footprint * float(texelsPerVoxel));
    if (texelWeight <= 0.0) return 1.0 + cellTone;

    // Each face spans eight texels along its two axes. A diagonal cut exposes
    // the same voxel texture from the inside instead of restarting it per triangle.
    const uint3 texel = uint3(frac(voxelCoordinates) * float(texelsPerVoxel));
    const uint3 textureKey = cell * texelsPerVoxel + texel;
    const float texelTone = 0.10 * (surfaceGrainHash(textureKey.xzy) - 0.5) * texelWeight;
    return 1.0 + cellTone + texelTone;
}
