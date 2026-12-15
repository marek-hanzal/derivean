#pragma once

// Three-dimensional permuted congruential hash from Jarzynski & Olano (2020), see docs/credits.md.
float surfaceGrainHash(uint3 address) {
    uint3 value = address * 1664525u + 1013904223u;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    value ^= value >> 16u;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    return float(value.z >> 8u) * (1.0 / 16777216.0);
}

// Anti-aliased micro-grain modulation for strictly matte mineral voxel surfaces.
float surfaceVoxelGain(float3 voxelCoordinates, float2 faceCoordinates, uint2 originCells, uint faceAxis) {
    const uint texelsPerAxis = 8u;
    const float2 texelCoordinates = faceCoordinates * float(texelsPerAxis);
    const float footprint = max(length(ddx(texelCoordinates)), length(ddy(texelCoordinates)));
    // Suppress unresolved texels smoothly before they can shimmer as the camera moves.
    const float weight = 1.0 - smoothstep(0.35, 0.80, footprint);
    if (weight <= 0.0) return 1.0;

    const uint3 cell = asuint(int3(floor(voxelCoordinates))) + uint3(originCells.x, 0u, originCells.y);
    const uint2 texel = uint2(frac(faceCoordinates) * float(texelsPerAxis));
    const uint3 address = cell * texelsPerAxis + uint3(texel, faceAxis);
    return 1.0 + 0.20 * (surfaceGrainHash(address) - 0.5) * weight;
}
