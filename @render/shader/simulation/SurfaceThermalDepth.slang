#pragma once

// Negative depth means no planetary column measurement. Zero is a valid dry column.
float resolveSurfaceThermalColumnDepthMeters(float depthMeters, float fallbackDepthMeters) {
    return depthMeters >= 0.0 ? depthMeters : fallbackDepthMeters;
}

float computePlanetaryFluidElevationOffsetMeters(float thermalColumnDepthMeters, float planetReferenceDepthMeters) {
    return planetReferenceDepthMeters > 0.0
        ? resolveSurfaceThermalColumnDepthMeters(thermalColumnDepthMeters, planetReferenceDepthMeters) -
            planetReferenceDepthMeters
        : 0.0;
}

float interpolateSurfaceThermalColumnDepthMeters(float4 depthMeters, float4 weights) {
    if (all(depthMeters >= 0.0)) {
        return dot(depthMeters, weights);
    }

    const float4 knownWeights = float4(
        depthMeters.x >= 0.0 ? weights.x : 0.0,
        depthMeters.y >= 0.0 ? weights.y : 0.0,
        depthMeters.z >= 0.0 ? weights.z : 0.0,
        depthMeters.w >= 0.0 ? weights.w : 0.0
    );
    const float totalWeight = dot(knownWeights, float4(1.0));
    return totalWeight > 0.0 ? dot(depthMeters, knownWeights) / totalWeight : -1.0;
}
