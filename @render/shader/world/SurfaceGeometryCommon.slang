#pragma once

bool usesRigidSurfaceBlocks(
    uint domainIndex,
    float surfaceMaterialIndex,
    uint4 rigidSurfaceMaterialSlots
) {
    if (domainIndex != 0u) {
        return false;
    }
    const uint materialIndex = min(uint(surfaceMaterialIndex + 0.5), 127u);
    return (rigidSurfaceMaterialSlots[materialIndex / 32u] & (1u << (materialIndex % 32u))) != 0u;
}

float surfaceBlockElevationMeters(float elevationMeters, float layerStepMeters, bool usesBlocks) {
    return usesBlocks ? floor(elevationMeters / layerStepMeters) * layerStepMeters : elevationMeters;
}

float surfaceBlockToSharedCornerWeight(float2 domainLocalCornerMeters, float domainHalfSpanMeters) {
    const float edgeFraction = max(abs(domainLocalCornerMeters.x), abs(domainLocalCornerMeters.y)) / domainHalfSpanMeters;
    // Rigid blocks morph from the 19.2 m core to shared corners before the 32 m D0 boundary (#108).
    return smoothstep(0.60, 0.96, edgeFraction);
}

bool canShareSurfaceCorner(float4 elevationsMeters, float cliffThresholdMeters) {
    const float lowest = min(min(elevationsMeters.x, elevationsMeters.y), min(elevationsMeters.z, elevationsMeters.w));
    const float highest = max(max(elevationsMeters.x, elevationsMeters.y), max(elevationsMeters.z, elevationsMeters.w));
    return highest - lowest <= cliffThresholdMeters;
}

float averageSharedSurfaceCornerHeightMeters(float4 curvedHeightsMeters) {
    // Integer accumulation keeps shared corners bit-identical even under Metal fast-math (#108).
    const int4 roundedHeights = int4(round(curvedHeightsMeters * 16384.0));
    return float((roundedHeights.x + roundedHeights.y) + (roundedHeights.z + roundedHeights.w)) * (0.25 / 16384.0);
}

float sampleTriangulatedSurfaceHeightMeters(float4 heights, float2 cellFraction) {
    // SurfaceColumnGpu.vert splits the top along its southwest to northeast diagonal.
    if (cellFraction.y <= cellFraction.x) {
        return heights.x + cellFraction.x * (heights.y - heights.x) + cellFraction.y * (heights.z - heights.y);
    }
    return heights.x + cellFraction.x * (heights.z - heights.w) + cellFraction.y * (heights.w - heights.x);
}
