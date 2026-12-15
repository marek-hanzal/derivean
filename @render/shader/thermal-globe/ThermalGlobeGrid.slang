#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"

struct ThermalGlobeEdgeSample {
    float gridDistancePixels;
    float3 overlayColor;
    float overlayCoverage;
};

ThermalGlobeEdgeSample evaluateThermalGlobeEdges(
    uint region,
    float3 direction,
    float3 rightDirectionStep,
    float3 downDirectionStep,
    bool showGrid,
    bool showEdgeOverlay
) {
    ThermalGlobeEdgeSample sample;
    sample.gridDistancePixels = 1.0e6;
    sample.overlayColor = float3(0.0);
    sample.overlayCoverage = 0.0;
    if (!showGrid && !showEdgeOverlay) {
        return sample;
    }

    const GlobeVoronoiCellRecord cell = loadGlobeCellTopology(region);
    const float3 cellCenter = cell.directionAndAngularRadius.xyz;
    const uint neighborCount = cell.neighborCellsHighAndCount.z;
    const uint totalEdgeCount = uniforms.regionalGridCountsAndFlags.y;

    float closestGridDistanceSquared = 1.0e6;
    for (uint neighborSlot = 0u; neighborSlot < neighborCount; ++neighborSlot) {
        const uint sharedRegion = readCellNeighborIndex(cell, neighborSlot);
        const float3 bisectorNormal = cellCenter - loadGlobeCellTopology(sharedRegion).directionAndAngularRadius.xyz;
        // The spherical Voronoi boundary is dot(direction, bisectorNormal) == 0.
        // Differentiate that same plane on both sides of the edge, including when the winning cell changes.
        const float planeDistance = dot(direction, bisectorNormal);
        const float2 pixelGradient = float2(dot(rightDirectionStep, bisectorNormal), dot(downDirectionStep, bisectorNormal));
        const float distanceSquared = planeDistance * planeDistance / max(dot(pixelGradient, pixelGradient), 1.0e-20);
        if (showGrid) {
            closestGridDistanceSquared = min(closestGridDistanceSquared, distanceSquared);
        }
        if (showEdgeOverlay) {
            const uint edgeIndex = readCellIncidentEdgeIndex(cell, neighborSlot);
            if (edgeIndex < totalEdgeCount) {
                const float4 overlayStyle = loadGlobeEdgeOverlay(edgeIndex).colorAndWeight;
                if (overlayStyle.w > 0.0) {
                    const float distancePixels = sqrt(distanceSquared);
                    const float halfWidthPixels = 0.9 * overlayStyle.w;
                    const float edgeCoverage = saturate(halfWidthPixels + 0.8 - distancePixels);
                    if (edgeCoverage > sample.overlayCoverage) {
                        sample.overlayCoverage = edgeCoverage;
                        sample.overlayColor = overlayStyle.xyz;
                    }
                }
            }
        }
    }
    if (showGrid) {
        sample.gridDistancePixels = sqrt(closestGridDistanceSquared);
    }
    return sample;
}

float3 drawThermalGlobeGrid(float3 displayColor, float distancePixels, float planetCoverage) {
    const float border = 0.62 * saturate(1.7 - distancePixels) * planetCoverage;
    const float line = 0.86 * saturate(1.1 - distancePixels) * planetCoverage;
    const float3 darkBorder = float3(0.06, 0.09, 0.14);
    const float3 lightStroke = float3(0.82, 0.90, 0.99);
    return lerp(lerp(displayColor, darkBorder, border), lightStroke, line);
}

float3 drawThermalGlobeEdgeOverlay(float3 displayColor, ThermalGlobeEdgeSample edgeSample, float planetCoverage) {
    if (edgeSample.overlayCoverage <= 0.0) {
        return displayColor;
    }
    const float haloWeight = saturate(edgeSample.overlayCoverage * 1.45) * 0.65 * planetCoverage;
    const float strokeWeight = edgeSample.overlayCoverage * 0.94 * planetCoverage;
    const float3 darkHalo = float3(0.04, 0.05, 0.08);
    return lerp(lerp(displayColor, darkHalo, haloWeight), edgeSample.overlayColor, strokeWeight);
}
