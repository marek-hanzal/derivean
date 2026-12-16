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

// Anti-aliased multi-scale passive matte rock/scoria diffuse albedo micro-grain across 4 scales:
// 1/8-voxel sub-texels + 1-voxel + 4-voxel + 16-voxel crust plates (scaling dynamically with surfaceCellsPerMeter).
// Modulates strictly passive matte diffuse reflectance (+/-19%) and never fabricates thermal emission.
float evaluateSurfaceMatteAlbedoGrain(
    float3 voxelCoordinates,
    float2 faceCoordinates,
    uint2 originCells,
    uint faceAxis
) {
    const uint subTexelsPerVoxel = 8u;
    const float2 subTexelCoordinates = faceCoordinates * float(subTexelsPerVoxel);
    const float subTexelFootprint = max(length(ddx(subTexelCoordinates)), length(ddy(subTexelCoordinates)));
    const float subTexelWeight = 1.0 - smoothstep(0.35, 0.85, subTexelFootprint);

    const float voxelFootprint = max(length(ddx(faceCoordinates)), length(ddy(faceCoordinates)));
    const float voxelWeight = 1.0 - smoothstep(0.35, 0.90, voxelFootprint);

    const float2 macroCoordinates = faceCoordinates * 0.25;
    const float macroFootprint = max(length(ddx(macroCoordinates)), length(ddy(macroCoordinates)));
    const float macroWeight = 1.0 - smoothstep(0.35, 0.95, macroFootprint);

    const float2 plateCoordinates = faceCoordinates * 0.0625;
    const float plateFootprint = max(length(ddx(plateCoordinates)), length(ddy(plateCoordinates)));
    const float plateWeight = 1.0 - smoothstep(0.35, 0.95, plateFootprint);

    const uint3 worldCellAddress = asuint(int3(floor(voxelCoordinates))) + uint3(originCells.x, 0u, originCells.y);

    float signedAlbedoNoise = 0.0;
    if (subTexelWeight > 0.0) {
        const uint2 subTexel = uint2(frac(faceCoordinates) * float(subTexelsPerVoxel));
        const uint3 subAddress = worldCellAddress * subTexelsPerVoxel + uint3(subTexel, faceAxis);
        signedAlbedoNoise += 0.42 * (surfaceGrainHash(subAddress) * 2.0 - 1.0) * subTexelWeight;
    }
    if (voxelWeight > 0.0) {
        const uint3 voxelAddress = worldCellAddress + uint3(19u * faceAxis, 37u, 73u);
        signedAlbedoNoise += 0.36 * (surfaceGrainHash(voxelAddress) * 2.0 - 1.0) * voxelWeight;
    }
    if (macroWeight > 0.0) {
        const uint3 macroBlockAddress = worldCellAddress >> 2u;
        const uint3 macroAddress = macroBlockAddress + uint3(97u, 53u * faceAxis, 193u);
        signedAlbedoNoise += 0.30 * (surfaceGrainHash(macroAddress) * 2.0 - 1.0) * macroWeight;
    }
    if (plateWeight > 0.0) {
        const uint3 plateBlockAddress = worldCellAddress >> 4u;
        const uint3 plateAddress = plateBlockAddress + uint3(211u, 107u * faceAxis, 389u);
        signedAlbedoNoise += 0.24 * (surfaceGrainHash(plateAddress) * 2.0 - 1.0) * plateWeight;
    }

    return clamp(1.0 + 0.19 * signedAlbedoNoise, 0.80, 1.20);
}
