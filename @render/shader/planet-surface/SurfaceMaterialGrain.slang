#pragma once

// Integer lattice hash from ancient/original's Common.slang. See rendering credits.
float surfaceGrainHash(uint3 cell) {
    uint hash = cell.x * 374761393u + cell.y * 668265263u + cell.z * 2147483647u;
    hash = (hash ^ (hash >> 13u)) * 1274126177u;
    return float(hash ^ (hash >> 16u)) * (1.0 / 4294967296.0);
}

float surfaceVoxelGain(float3 voxelCoordinates, uint2 originCells, uint faceAxis) {
    const uint texelsPerAxis = 8u;
    const float2 faceCoordinates = faceAxis == 0u ? voxelCoordinates.zy :
        faceAxis == 1u ? voxelCoordinates.xz : voxelCoordinates.xy;
    const float2 texelCoordinates = faceCoordinates * float(texelsPerAxis);
    const float footprint = max(length(ddx(texelCoordinates)), length(ddy(texelCoordinates)));
    // Suppress unresolved texels before they can flicker as the camera moves.
    const float weight = 1.0 - smoothstep(0.35, 0.80, footprint);
    if (weight <= 0.0) return 1.0;

    const uint3 cell = asuint(int3(floor(voxelCoordinates))) + uint3(originCells.x, 0u, originCells.y);
    const uint2 texel = uint2(frac(faceCoordinates) * float(texelsPerAxis));
    const uint3 faceTexel = faceAxis == 0u ? uint3(0u, texel.y, texel.x) :
        faceAxis == 1u ? uint3(texel.x, 1u, texel.y) : uint3(texel.x, texel.y, 2u);
    return 1.0 + 0.18 * (surfaceGrainHash(cell * texelsPerAxis + faceTexel) - 0.5) * weight;
}
