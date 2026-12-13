#pragma once

#include "thermal-globe/IntersectGlobeColumns.slang"
#include "thermal-globe/SurfaceLocationArrow.slang"
#include "thermal-globe/ThermalGlobeGrid.slang"

// PackPlateMap.cpp stores color and height, tangent direction and relative speed,
// then four stroke indices per cell followed by the shared boundary palette.
float3 drawPlateBoundary(float3 color, GlobeRegion region, float2 cellPixels, float coverage) {
    const uint count = uniforms.regionalGridCounts.x;
    const float4 sides = loadGlobeCellVisual(2u * count + globeColumnIndex(region));
    if (!any(sides > 0.0)) return color;
    const float2 tile = clamp(floor(region.coordinates), 0.0, float(uniforms.regionalGridCounts.y - 1u));
    const float2 offset = saturate(region.coordinates - tile);
    const float4 distances = float4(offset.x, 1.0 - offset.x, offset.y, 1.0 - offset.y) * cellPixels.xxyy;
    float nearest = 1.0e6;
    uint stroke = 0u;
    [unroll]
    for (uint side = 0u; side < 4u; ++side) {
        if (sides[side] > 0.0 && distances[side] < nearest) {
            nearest = distances[side];
            stroke = uint(sides[side]);
        }
    }
    const float3 ink = loadGlobeCellVisual(3u * count + stroke).xyz;
    const float width = min(1.7, 0.22 * min(cellPixels.x, cellPixels.y));
    return lerp(color, ink, saturate(width + 0.5 - nearest) * coverage);
}

// Sample a single actual owner at each glyph center. Every pixel in a glyph
// must share its heading, even when the tip crosses an edge or a panel seam.
float3 plateArrow(float2 center, float2 pixelSize) {
    const uint count = uniforms.regionalGridCounts.x;
    float4 motion;
    float2 heading;
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float2 mapPoint = center / uniforms.mapScaleAndVisibility.xy;
        const float2 angles = mapPoint * radians(float2(180.0, 90.0)) + uniforms.mapCenterRadiansAndHeightBoundsMeters.xy;
        if (abs(mapPoint.x) > 1.0 || abs(angles.y) >= radians(90.0)) return float3(0.0);
        const float3 radial = directionFromThermalMapCoordinates(degrees(angles));
        const float3 east = float3(-sin(angles.x), 0.0, -cos(angles.x));
        motion = loadGlobeCellVisual(count + globeColumnIndex(locateThermalGlobeRegion(radial)));
        // As in ProjectFlatSurfaceMarker, longitude expands by the secant of latitude.
        heading = float2(dot(motion.xyz, east), dot(motion.xyz, cross(radial, east)) * cos(angles.y));
    } else {
        const float3 camera = uniforms.cameraPositionAndRadius.xyz;
        const float3 ray = normalize(mul(uniforms.clipToRay, float4(center, 1.0, 0.0)).xyz);
        const float3 closest = camera - ray * dot(camera, ray);
        float distanceFromClosest;
        float3 surfaceNormal;
        GlobeRegion owner;
        if (intersectGlobeColumns(closest, ray, 1.0e-6, distanceFromClosest, surfaceNormal, owner) < 1.0) {
            return float3(0.0);
        }
        motion = loadGlobeCellVisual(count + globeColumnIndex(owner));
        // Differentiate the perspective divide along the measured velocity. The
        // orthogonal columns of clipToRay include inverse projection scales.
        const float3 right = mul(uniforms.clipToRay, float4(1.0, 0.0, 0.0, 0.0)).xyz;
        const float3 up = mul(uniforms.clipToRay, float4(0.0, 1.0, 0.0, 0.0)).xyz;
        const float3 forward = mul(uniforms.clipToRay, float4(0.0, 0.0, 1.0, 0.0)).xyz;
        const float2 projected = float2(dot(right, motion.xyz) / dot(right, right), dot(up, motion.xyz) / dot(up, up));
        heading = (projected - center * dot(forward, motion.xyz)) / pixelSize;
    }
    if (dot(heading, heading) == 0.0) return float3(0.0);
    return float3(normalize(heading), motion.w);
}

// Relief replaces the boundary plane with signed basal displacement colors. Keep dots
// inside their own column, fading only where foreshortening leaves too few pixels.
float3 drawBasalDisplacement(float3 color, GlobeRegion region, float2 cellPixels, float scale, float coverage) {
    const float4 base = loadGlobeCellVisual(2u * uniforms.regionalGridCounts.x + globeColumnIndex(region));
    if (base.w == 0.0) return color;
    const float radius = min(7.0 * scale, 0.21 * min(cellPixels.x, cellPixels.y));
    const float distance = length((frac(region.coordinates) - 0.5) * cellPixels);
    const float opacity = coverage * saturate(radius - 0.5);
    const float outline = opacity * saturate(radius + 0.5 + 0.8 * scale - distance);
    const float inside = opacity * saturate(radius + 0.5 - distance);
    return lerp(lerp(color, float3(0.06, 0.06, 0.09), outline), base.xyz, inside);
}

float3 drawPlateMotion(float3 color, GlobeRegion region, float3 direction, float3 rightStep, float3 downStep,
                       float2 clipCoordinates, float2 pixelSize, float coverage) {
    const float2 cellPixels = gridCellSizePixels(region, direction, rightStep, downStep);
    // Keep the sample spacing readable on a small display and scale with drawable resolution.
    const float scale = clamp(2.0 / (pixelSize.y * 900.0), 1.0, 2.5);
    if (uniforms.regionalGridCounts.w == 3u) {
        color = drawBasalDisplacement(color, region, cellPixels, scale, coverage);
    } else {
        color = drawPlateBoundary(color, region, cellPixels, coverage);
    }
    const float2 stepSize = 52.0 * scale * pixelSize;
    const float2 center = (floor(clipCoordinates / stepSize) + 0.5) * stepSize;
    const float2 offset = (clipCoordinates - center) / (pixelSize * scale);
    if (dot(offset, offset) > 16.0 * 16.0 || any(abs(center) > 1.0)) return color;
    const float3 arrow = plateArrow(center, pixelSize);
    if (arrow.z <= 0.0) return color;
    const float2 point = float2(dot(offset, arrow.xy), abs(dot(offset, float2(-arrow.y, arrow.x))));
    const float halfLength = 4.0 + 9.0 * arrow.z;
    const float2 tip = float2(halfLength, 0.0);
    const float distance = min(distanceToArrowEdge(point, -tip, tip),
                               distanceToArrowEdge(point, tip, tip + float2(-4.2, 3.5)));
    const float3 outline = lerp(color, float3(0.02, 0.04, 0.08), 0.86 * coverage * saturate((2.3 - distance) * scale));
    return lerp(outline, float3(1.0), coverage * saturate((1.3 - distance) * scale));
}
