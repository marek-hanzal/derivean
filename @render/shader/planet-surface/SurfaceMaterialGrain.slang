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

struct SurfaceMaterialMicroGrain {
    float albedoScale;
    float thermalEmissivity;
    float signedThermalRoughness;
};

// Anti-aliased multi-scale matte rock/scoria micro-grain across 4 scales:
// 1.56 cm sub-voxel + 12.5 cm 1-voxel + 0.5 m 4-voxel + 2.0 m 16-voxel crust plates.
// Modulates strictly matte diffuse albedo (+/-19%) and matte vesicular thermal emissivity (0.76..0.98)
// plus subtle matte crust thermal roughness so hot and cool terrain stay richly readable from 0.5 m to >200 m.
SurfaceMaterialMicroGrain evaluateSurfaceMaterialMicroGrain(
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
    float signedEmissivityNoise = 0.0;
    if (subTexelWeight > 0.0) {
        const uint2 subTexel = uint2(frac(faceCoordinates) * float(subTexelsPerVoxel));
        const uint3 subAddress = worldCellAddress * subTexelsPerVoxel + uint3(subTexel, faceAxis);
        const float sample = surfaceGrainHash(subAddress) * 2.0 - 1.0;
        signedAlbedoNoise += 0.42 * sample * subTexelWeight;
        signedEmissivityNoise += 0.30 * sample * subTexelWeight;
    }
    if (voxelWeight > 0.0) {
        const uint3 voxelAddress = worldCellAddress + uint3(19u * faceAxis, 37u, 73u);
        const float sample = surfaceGrainHash(voxelAddress) * 2.0 - 1.0;
        const float emissivitySample = surfaceGrainHash(voxelAddress ^ uint3(131u, 257u, 521u)) * 2.0 - 1.0;
        signedAlbedoNoise += 0.36 * sample * voxelWeight;
        signedEmissivityNoise += 0.36 * emissivitySample * voxelWeight;
    }
    if (macroWeight > 0.0) {
        const uint3 macroBlockAddress = worldCellAddress >> 2u;
        const uint3 macroAddress = macroBlockAddress + uint3(97u, 53u * faceAxis, 193u);
        const float sample = surfaceGrainHash(macroAddress) * 2.0 - 1.0;
        const float emissivitySample = surfaceGrainHash(macroAddress ^ uint3(313u, 617u, 911u)) * 2.0 - 1.0;
        signedAlbedoNoise += 0.30 * sample * macroWeight;
        signedEmissivityNoise += 0.36 * emissivitySample * macroWeight;
    }
    if (plateWeight > 0.0) {
        const uint3 plateBlockAddress = worldCellAddress >> 4u;
        const uint3 plateAddress = plateBlockAddress + uint3(211u, 107u * faceAxis, 389u);
        const float sample = surfaceGrainHash(plateAddress) * 2.0 - 1.0;
        const float emissivitySample = surfaceGrainHash(plateAddress ^ uint3(431u, 739u, 1021u)) * 2.0 - 1.0;
        signedAlbedoNoise += 0.24 * sample * plateWeight;
        signedEmissivityNoise += 0.34 * emissivitySample * plateWeight;
    }

    const float clampedThermalNoise = clamp(signedEmissivityNoise, -1.0, 1.0);
    SurfaceMaterialMicroGrain result;
    result.albedoScale = clamp(1.0 + 0.19 * signedAlbedoNoise, 0.80, 1.20);
    result.thermalEmissivity = clamp(0.87 + 0.11 * clampedThermalNoise, 0.76, 0.98);
    result.signedThermalRoughness = clampedThermalNoise;
    return result;
}
