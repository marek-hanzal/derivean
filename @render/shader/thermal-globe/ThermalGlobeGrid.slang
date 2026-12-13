#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"

float2 globePanelAngleStep(float3 direction, float3 directionStep) {
    return (direction.z * directionStep.xy - direction.xy * directionStep.z) /
        (direction.z * direction.z + direction.xy * direction.xy);
}

float2 gridCellSizePixels(GlobeRegion region, float3 direction, float3 rightDirectionStep, float3 downDirectionStep) {
    // Differentiate the two panel angles in one frame even across a panel seam.
    // Taking derivatives of the winning panel's coordinates would cross a discontinuity.
    const float3 localDirection = globePanelCoordinates(direction, region.panel);
    const float2 rightStep = globePanelAngleStep(localDirection, globePanelCoordinates(rightDirectionStep, region.panel));
    const float2 downStep = globePanelAngleStep(localDirection, globePanelCoordinates(downDirectionStep, region.panel));
    const float2 radiansPerPixel = sqrt(max(rightStep * rightStep + downStep * downStep, 1.0e-20));
    return (radians(90.0) / float(uniforms.regionalGridCounts.y)) / radiansPerPixel;
}

float gridDistancePixels(GlobeRegion region, float3 direction, float3 rightDirectionStep, float3 downDirectionStep) {
    const float2 edgeDistance = abs(region.coordinates - round(region.coordinates));
    const float2 distancePixels = edgeDistance * gridCellSizePixels(region, direction, rightDirectionStep, downDirectionStep);
    return min(distancePixels.x, distancePixels.y);
}

float3 drawThermalGlobeGrid(float3 displayColor, float distancePixels, float planetCoverage) {
    const float border = 0.62 * saturate(1.7 - distancePixels) * planetCoverage;
    const float line = 0.86 * saturate(1.1 - distancePixels) * planetCoverage;
    const float3 darkBorder = float3(0.06, 0.09, 0.14);
    const float3 lightStroke = float3(0.82, 0.90, 0.99);
    return lerp(lerp(displayColor, darkBorder, border), lightStroke, line);
}
