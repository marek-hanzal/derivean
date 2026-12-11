#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"

float gridDistancePixels(uint region, float3 direction, float3 rightDirectionStep, float3 downDirectionStep) {
    const GlobeVoronoiCellRecord cell = loadGlobeCellTopology(region);
    const float3 cellCenter = cell.directionAndAngularRadius.xyz;
    const uint neighborCount = cell.neighborCellsHighAndCount.z;

    float closestGridDistanceSquared = 1.0e6;
    for (uint neighborSlot = 0u; neighborSlot < neighborCount; ++neighborSlot) {
        const uint sharedRegion = readCellNeighborIndex(cell, neighborSlot);
        const float3 bisectorNormal = cellCenter - loadGlobeCellTopology(sharedRegion).directionAndAngularRadius.xyz;
        // The spherical Voronoi boundary is dot(direction, bisectorNormal) == 0.
        // Differentiate that same plane on both sides of the edge, including when the winning cell changes.
        const float planeDistance = dot(direction, bisectorNormal);
        const float2 pixelGradient = float2(dot(rightDirectionStep, bisectorNormal), dot(downDirectionStep, bisectorNormal));
        const float distanceSquared = planeDistance * planeDistance / max(dot(pixelGradient, pixelGradient), 1.0e-20);
        closestGridDistanceSquared = min(closestGridDistanceSquared, distanceSquared);
    }
    return sqrt(closestGridDistanceSquared);
}

float3 drawThermalGlobeGrid(float3 displayColor, float distancePixels, float planetCoverage) {
    const float border = 0.62 * saturate(1.7 - distancePixels) * planetCoverage;
    const float line = 0.86 * saturate(1.1 - distancePixels) * planetCoverage;
    const float3 darkBorder = float3(0.06, 0.09, 0.14);
    const float3 lightStroke = float3(0.82, 0.90, 0.99);
    return lerp(lerp(displayColor, darkBorder, border), lightStroke, line);
}
