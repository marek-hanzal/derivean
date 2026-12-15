#pragma once

#include "thermal-globe/ThermalGlobeBuffers.slang"

float3 drawThermalGlobeVectorOverlay(
    float3 displayColor,
    uint region,
    float3 direction,
    float3 rightDirectionStep,
    float3 downDirectionStep,
    float planetCoverage
) {
    const float4 tangentAndStrength = loadGlobeCellVisual(region).tangentVectorAndStrength;
    const float strength = tangentAndStrength.w;
    if (strength <= 0.01) {
        return displayColor;
    }

    const float4 centerAndRadius = loadGlobeCellTopology(region).directionAndAngularRadius;
    const float3 cellCenter = centerAndRadius.xyz;
    const float cellAngularRadius = centerAndRadius.w;
    if (cellAngularRadius <= 1.0e-6) {
        return displayColor;
    }

    const float3 projectedTangent = tangentAndStrength.xyz - cellCenter * dot(tangentAndStrength.xyz, cellCenter);
    const float tangentLengthSquared = dot(projectedTangent, projectedTangent);
    if (tangentLengthSquared <= 1.0e-10) {
        return displayColor;
    }
    const float3 arrowAxis = projectedTangent * rsqrt(tangentLengthSquared);
    const float3 sideAxis = normalize(cross(cellCenter, arrowAxis));

    const float inverseRadius = rcp(cellAngularRadius);
    const float2 axisGradient = float2(dot(rightDirectionStep, arrowAxis), dot(downDirectionStep, arrowAxis)) * inverseRadius;
    const float2 sideGradient = float2(dot(rightDirectionStep, sideAxis), dot(downDirectionStep, sideAxis)) * inverseRadius;
    const float pixelScale = max(length(axisGradient), length(sideGradient));
    const float cellRadiusPixels = rcp(max(pixelScale, 1.0e-5));
    const float zoomVisibility = smoothstep(3.5, 8.0, cellRadiusPixels) * planetCoverage;
    if (zoomVisibility <= 0.001) {
        return displayColor;
    }

    const float3 localDisplacement = direction - cellCenter;
    const float alongAxis = dot(localDisplacement, arrowAxis) * inverseRadius;
    const float acrossAxis = dot(localDisplacement, sideAxis) * inverseRadius;

    const float halfLength = 0.22 + 0.34 * saturate(strength);
    const float headLength = 0.24 + 0.14 * saturate(strength);
    const float headHalfWidth = 0.54 * headLength;
    const float shaftEnd = halfLength - 0.65 * headLength;
    const float shaftHalfWidth = max(0.065, 0.90 / cellRadiusPixels);

    const float clampedShaftPosition = clamp(alongAxis, -halfLength, shaftEnd);
    const float shaftDistance = length(float2(alongAxis - clampedShaftPosition, acrossAxis)) - shaftHalfWidth;

    const float2 localHead = float2(halfLength - alongAxis, abs(acrossAxis));
    const float2 headEdge = float2(headLength, headHalfWidth);
    const float edgeProjection = saturate(dot(localHead, headEdge) / dot(headEdge, headEdge));
    const float2 toSlantedEdge = localHead - headEdge * edgeProjection;
    const float2 toBaseEdge = float2(localHead.x - headLength, max(localHead.y - headHalfWidth, 0.0));
    const bool insideHead = localHead.x >= 0.0 && localHead.x <= headLength &&
        localHead.y * headLength <= localHead.x * headHalfWidth;
    const float headDistance = (insideHead ? -1.0 : 1.0) * sqrt(min(dot(toSlantedEdge, toSlantedEdge), dot(toBaseEdge, toBaseEdge)));

    const float arrowDistancePixels = min(shaftDistance, headDistance) * cellRadiusPixels;
    const float haloWeight = saturate(1.75 - arrowDistancePixels) * 0.72 * zoomVisibility;
    const float coreWeight = saturate(0.85 - arrowDistancePixels) * 0.95 * zoomVisibility;
    const float3 darkHalo = float3(0.04, 0.06, 0.10);
    const float3 arrowColor = lerp(float3(0.74, 0.94, 1.0), float3(1.0, 0.96, 0.78), saturate(strength));
    return lerp(lerp(displayColor, darkHalo, haloWeight), arrowColor, coreWeight);
}
