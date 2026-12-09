#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

float thermalGlobeGridDistancePixels(int region, float3 direction, float3 rightDirectionStep, float3 downDirectionStep,
    ConstantBuffer<ThermalGlobeUniforms> uniforms) {
    const float4 centerAndNeighborCount = uniforms.regionalDirections[region];
    const int neighborCount = int(centerAndNeighborCount.w);
    float closestDistanceSquared = 1.0e6;
    for (int neighbor = 0; neighbor < neighborCount; ++neighbor) {
        const uint sharedRegion = uniforms.regionalNeighborGroups[region * regionNeighborGroupsPerCell + neighbor / 4][neighbor % 4];
        const float3 bisectorNormal = centerAndNeighborCount.xyz - uniforms.regionalDirections[sharedRegion].xyz;
        // The spherical Voronoi boundary is dot(direction, bisectorNormal) == 0.
        // Differentiate that same plane on both sides of the edge, including when the winning cell changes.
        const float planeDistance = dot(direction, bisectorNormal);
        const float2 pixelGradient = float2(dot(rightDirectionStep, bisectorNormal), dot(downDirectionStep, bisectorNormal));
        closestDistanceSquared = min(closestDistanceSquared,
            planeDistance * planeDistance / max(dot(pixelGradient, pixelGradient), 1.0e-20));
    }
    return sqrt(closestDistanceSquared);
}

float3 drawThermalGlobeGrid(float3 displayColor, float distancePixels, float planetCoverage) {
    const float border = 0.62 * saturate(1.7 - distancePixels) * planetCoverage;
    const float line = 0.86 * saturate(1.1 - distancePixels) * planetCoverage;
    const float3 darkBorder = float3(0.06, 0.09, 0.14);
    const float3 lightStroke = float3(0.82, 0.90, 0.99);
    return lerp(lerp(displayColor, darkBorder, border), lightStroke, line);
}
