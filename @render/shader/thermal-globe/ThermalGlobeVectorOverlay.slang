#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"
#include "thermal-globe/ThermalGlobeBuffers.slang"

float4 sampleVectorFieldAtAnchor(float3 anchorDirection) {
    const ThermalGlobeRegionSample anchorSample = sampleThermalGlobeRegion(anchorDirection);
    const float4 vector0 = loadGlobeCellVisual(anchorSample.triangleVertices.x).tangentVectorAndStrength;
    const float4 vector1 = loadGlobeCellVisual(anchorSample.triangleVertices.y).tangentVectorAndStrength;
    const float4 vector2 = loadGlobeCellVisual(anchorSample.triangleVertices.z).tangentVectorAndStrength;
    const float3 weights = anchorSample.barycentricWeights;
    const float3 blendedTangent =
        vector0.xyz * (vector0.w * weights.x) +
        vector1.xyz * (vector1.w * weights.y) +
        vector2.xyz * (vector2.w * weights.z);
    const float blendedStrength = vector0.w * weights.x + vector1.w * weights.y + vector2.w * weights.z;
    if (blendedStrength > 0.01 && dot(blendedTangent, blendedTangent) > 1.0e-10) {
        return float4(blendedTangent, blendedStrength);
    }

    // Sparse-trench pickup (e.g. narrow Slab Pull zones): inspect 1-ring Voronoi neighbors of anchorSample.nearestCell
    // with zero extra hierarchy walks so narrow trenches stay legible across the entire tile.
    const GlobeVoronoiCellRecord anchorCell = loadGlobeCellTopology(anchorSample.nearestCell);
    const uint neighborCount = anchorCell.neighborCellsHighAndCount.z;
    float4 strongest = loadGlobeCellVisual(anchorSample.nearestCell).tangentVectorAndStrength;
    for (uint neighborSlot = 0u; neighborSlot < neighborCount; ++neighborSlot) {
        const uint neighborCell = readCellNeighborIndex(anchorCell, neighborSlot);
        const float4 candidate = loadGlobeCellVisual(neighborCell).tangentVectorAndStrength;
        if (candidate.w > strongest.w) {
            strongest = candidate;
        }
    }
    return strongest;
}

float3 drawThermalGlobeVectorOverlay(
    float3 displayColor,
    uint region,
    float3 direction,
    float3 rightDirectionStep,
    float3 downDirectionStep,
    float planetCoverage
) {
    const float piValue = 3.14159265;
    const bool flatMapActive = uniforms.mapScaleAndVisibility.z > 0.5;
    float targetLatitudeRings = 24.0;
    if (flatMapActive) {
        targetLatitudeRings = 28.0 * max(uniforms.mapScaleAndVisibility.y, 1.0);
    } else {
        const float globeRadius = max(uniforms.cameraPositionAndRadius.w, 1.0e-4);
        const float cameraDistance = length(uniforms.cameraPositionAndRadius.xyz);
        const float visibleScale = globeRadius / max(cameraDistance - globeRadius, 0.06 * globeRadius);
        targetLatitudeRings = 60.0 * visibleScale;
    }
    const float latitudeRings = clamp(exp2(floor(log2(max(targetLatitudeRings, 12.0)) + 0.5)), 16.0, 256.0);
    const float latitudeStep = piValue / latitudeRings;
    const float latticeHalfRadius = 0.5 * latitudeStep;

    const float4 cellCenterAndRadius = loadGlobeCellTopology(region).directionAndAngularRadius;
    const bool usePerVoronoiCell = cellCenterAndRadius.w >= 0.85 * latticeHalfRadius;

    float3 anchorCenter;
    float arrowAngularRadius;
    float4 tangentAndStrength;
    if (usePerVoronoiCell) {
        anchorCenter = cellCenterAndRadius.xyz;
        arrowAngularRadius = cellCenterAndRadius.w;
        tangentAndStrength = loadGlobeCellVisual(region).tangentVectorAndStrength;
    } else {
        const float latitude = asin(clamp(direction.y, -1.0, 1.0));
        const float longitude = atan2(-direction.z, direction.x);
        const float ringIndex = clamp(floor((latitude + 0.5 * piValue) / latitudeStep), 0.0, latitudeRings - 1.0);
        const float ringLatitude = -0.5 * piValue + (ringIndex + 0.5) * latitudeStep;
        const float cosineRingLatitude = max(cos(ringLatitude), 0.05);
        const float longitudeTileCount = max(6.0, floor(2.0 * latitudeRings * cosineRingLatitude + 0.5));
        const float longitudeStep = (2.0 * piValue) / longitudeTileCount;
        const float longitudeIndex = floor((longitude + piValue) / longitudeStep);
        const float tileLongitude = (longitudeIndex + 0.5) * longitudeStep - piValue;
        anchorCenter = float3(
            cos(ringLatitude) * cos(tileLongitude),
            sin(ringLatitude),
            -cos(ringLatitude) * sin(tileLongitude));
        arrowAngularRadius = latticeHalfRadius;
        tangentAndStrength = sampleVectorFieldAtAnchor(anchorCenter);
    }

    const float strength = tangentAndStrength.w;
    if (strength <= 0.01 || arrowAngularRadius <= 1.0e-6) {
        return displayColor;
    }

    const float3 projectedTangent = tangentAndStrength.xyz - anchorCenter * dot(tangentAndStrength.xyz, anchorCenter);
    const float tangentLengthSquared = dot(projectedTangent, projectedTangent);
    if (tangentLengthSquared <= 1.0e-12) {
        return displayColor;
    }
    const float3 arrowAxis = projectedTangent * rsqrt(tangentLengthSquared);
    const float3 sideAxis = normalize(cross(anchorCenter, arrowAxis));

    const float inverseRadius = rcp(arrowAngularRadius);
    const float2 axisGradient = float2(dot(rightDirectionStep, arrowAxis), dot(downDirectionStep, arrowAxis)) * inverseRadius;
    const float2 sideGradient = float2(dot(rightDirectionStep, sideAxis), dot(downDirectionStep, sideAxis)) * inverseRadius;
    const float pixelScale = max(length(axisGradient), length(sideGradient));
    const float tileRadiusPixels = rcp(max(pixelScale, 1.0e-5));
    const float zoomVisibility = smoothstep(3.0, 6.5, tileRadiusPixels) * planetCoverage;
    if (zoomVisibility <= 0.001) {
        return displayColor;
    }

    const float3 localDisplacement = direction - anchorCenter;
    const float alongAxis = dot(localDisplacement, arrowAxis) * inverseRadius;
    const float acrossAxis = dot(localDisplacement, sideAxis) * inverseRadius;

    const float clampedStrength = saturate(strength);
    const float halfLength = 0.28 + 0.44 * clampedStrength;
    const float headLength = 0.28 + 0.14 * clampedStrength;
    const float headHalfWidth = 0.56 * headLength;
    const float shaftEnd = halfLength - 0.62 * headLength;
    const float shaftHalfWidth = max(0.06, 1.05 / tileRadiusPixels);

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

    const float arrowDistancePixels = min(shaftDistance, headDistance) * tileRadiusPixels;
    const float haloWeight = saturate(1.90 - arrowDistancePixels) * 0.80 * zoomVisibility;
    const float coreWeight = saturate(0.85 - arrowDistancePixels) * 0.96 * zoomVisibility;
    const float3 darkHalo = float3(0.03, 0.05, 0.08);
    const float3 arrowColor = lerp(float3(0.76, 0.95, 1.0), float3(1.0, 0.97, 0.80), clampedStrength);
    return lerp(lerp(displayColor, darkHalo, haloWeight), arrowColor, coreWeight);
}
