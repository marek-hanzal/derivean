#pragma once

#include "thermal-globe/ThermalGlobeGrid.slang"

// Project the selected radial trace, not the column center. Keep the ring
// in screen pixels: its size carries no information about conduit width.
float magmaMarkerDistancePixels(uint cell, float3 marker, float2 clipCoordinates, float2 pixelSize) {
    if (uniforms.mapScaleAndVisibility.z > 0.5) {
        const float horizontal = length(marker.xz);
        const float longitude = horizontal > 0.0 ? atan2(-marker.z, marker.x) : 0.0;
        const float2 angles = float2(longitude, atan2(marker.y, horizontal));
        const float2 halfExtent = radians(float2(180.0, 90.0));
        const float2 scale = uniforms.mapScaleAndVisibility.xy / halfExtent;
        float2 offset = angles - uniforms.mapCenterRadiansAndHeightBoundsMeters.xy - clipCoordinates / scale;
        offset.x -= round(offset.x / radians(360.0)) * radians(360.0);
        return length(offset * scale / pixelSize);
    }

    const float radius = uniforms.cameraPositionAndRadius.w +
        loadGlobeCellVisual(cell).w / uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
    const float3 ray = marker * radius - uniforms.cameraPositionAndRadius.xyz;
    if (dot(ray, marker) >= 0.0) return 1.0e6;
    // Invert the orthogonal basis used by vertexMain for the camera ray.
    const float3 right = mul(uniforms.clipToRay, float4(1.0, 0.0, 0.0, 0.0)).xyz;
    const float3 up = mul(uniforms.clipToRay, float4(0.0, 1.0, 0.0, 0.0)).xyz;
    const float3 forward = mul(uniforms.clipToRay, float4(0.0, 0.0, 1.0, 0.0)).xyz;
    const float depth = dot(ray, forward);
    if (depth <= 0.0) return 1.0e6;
    const float2 projected = float2(dot(ray, right) / dot(right, right), dot(ray, up) / dot(up, up)) / depth;
    return length((projected - clipCoordinates) / pixelSize);
}

// The ring marks the strongest magma transfer or lava pulse. Limit it to its
// owner and fade it when the whole column is only a few pixels across.
float3 drawMagmaPath(float3 color, GlobeRegion region, float3 direction, float3 rightStep, float3 downStep,
                     float2 clipCoordinates, float2 pixelSize, float coverage) {
    const uint cell = globeColumnIndex(region);
    const float4 marker = loadGlobeCellVisual(uniforms.regionalGridCounts.x + cell);
    if (marker.w == 0.0) return color;
    const float2 size = gridCellSizePixels(region, direction, rightStep, downStep);
    const float scale = clamp(2.0 / (pixelSize.y * 900.0), 1.0, 2.5);
    const float radius = min(5.0 * scale, 0.22 * min(size.x, size.y));
    const float opacity = coverage * saturate(radius - 2.0);
    if (opacity == 0.0) return color;
    const float distance = abs(magmaMarkerDistancePixels(cell, marker.xyz, clipCoordinates, pixelSize) - radius);
    const float outline = opacity * saturate(1.5 * scale + 0.5 - distance);
    const float ink = opacity * saturate(0.55 * scale + 0.5 - distance);
    return lerp(lerp(color, float3(0.035), outline), float3(1.0), ink);
}
