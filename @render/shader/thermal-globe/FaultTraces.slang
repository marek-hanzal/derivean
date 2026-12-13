#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"

static const float3 faultBackground = float3(0.055, 0.090, 0.150);

// The strike and the radial direction span a plane through the planet's
// center. Measure perpendicular distance in pixels using derivatives of
// the direction, never derivatives of a cell number or a wrapped longitude.
float faultDistancePixels(float3 direction, float3 rightStep, float3 downStep, float4 plane, float3 strike) {
    const float across = dot(direction, plane.xyz);
    const float right = dot(rightStep, plane.xyz);
    // A meridian through the pole is vertical on the flat map. Its plane
    // distance vanishes with cos(latitude), even far from its longitude.
    const bool meridian = uniforms.mapScaleAndVisibility.z > 0.5 && plane.y == 0.0;
    const float down = meridian ? 0.0 : dot(downStep, plane.xyz);
    const float inverseLength = rsqrt(max(right * right + down * down, 1.0e-24));
    const float acrossPixels = across * inverseLength;
    const float2 normal = float2(right, down) * inverseLength;

    // Limit the arc to the two rays through origin ± strike * length/2.
    const float3 radial = cross(plane.xyz, strike);
    const float3 endPlane = (dot(direction, strike) < 0.0 ? -strike : strike) - radial * plane.w;
    // The projected end plane need not be perpendicular to the stroke,
    // especially near a pole. Test it at the nearest point on the centerline.
    const float2 gradient = float2(dot(rightStep, endPlane), dot(downStep, endPlane));
    const float pastEnd = dot(direction, endPlane) - acrossPixels * dot(gradient, normal);
    const float alongStep = abs(dot(gradient, float2(-normal.y, normal.x)));
    const float beyondPixels = max(0.0, pastEnd) / max(alongStep, 1.0e-12);
    return length(float2(acrossPixels, beyondPixels));
}

// Header and three records per trace match packFaultMap. Evaluate all traces
// before blending so a later empty part cannot erase an earlier stroke.
void sampleFaultColumn(uint cell, float3 direction, float3 rightStep, float3 downStep, inout float4 stroke) {
    const float4 header = loadGlobeCellVisual(cell);
    for (uint index = 0u; index < uint(header.y); ++index) {
        const uint offset = uint(header.x) + 3u * index;
        const float4 plane = loadGlobeCellVisual(offset);
        const float4 strike = loadGlobeCellVisual(offset + 1u);
        const float distance = faultDistancePixels(direction, rightStep, downStep, plane, strike.xyz);
        const float coverage = saturate(strike.w + 0.5 - distance);
        if (coverage > stroke.w) {
            stroke = float4(loadGlobeCellVisual(offset + 2u).xyz, coverage);
        }
    }
}

float3 drawFaultTraces(float3 background, GlobeRegion region, float3 direction, float3 rightStep, float3 downStep,
                       float edgeDistancePixels, float surfaceCoverage) {
    float4 stroke = float4(0.0);
    const uint cell = globeColumnIndex(region);
    sampleFaultColumn(cell, direction, rightStep, downStep, stroke);
    // The survey indexes the centerline, not its screen-space width. A
    // footprint straddling a panel edge or corner also needs adjacent arcs.
    const float reach = 2.3; // Largest half width plus half a pixel of antialiasing.
    if (edgeDistancePixels < reach && stroke.w < 1.0) {
        for (uint corner = 0u; corner < 4u; ++corner) {
            const float3 offset = ((corner & 1u) != 0u ? rightStep : -rightStep) +
                                  ((corner & 2u) != 0u ? downStep : -downStep);
            const uint neighbor = globeColumnIndex(locateThermalGlobeRegion(direction + reach * offset));
            if (neighbor != cell) {
                sampleFaultColumn(neighbor, direction, rightStep, downStep, stroke);
            }
        }
    }
    return lerp(background, stroke.xyz, stroke.w * surfaceCoverage);
}
