#pragma once

#include "thermal-globe/SampleThermalGlobeRegions.slang"

float3 globeWorldCoordinates(float3 local, uint panel) {
    const float3 cyclic = (panel & 1u) == 0u ? local : float3(local.x, -local.yz);
    return panel < 2u ? cyclic.zxy : (panel < 4u ? cyclic.yzx : cyclic);
}

// A column is bounded by four planes through the origin. In a panel frame
// each ratio x/z and y/z is monotone along a line until it leaves the panel.
float globeColumnExit(float3 entry, float3 ray, GlobeRegion region, out float3 nextWallNormal) {
    const float width = float(uniforms.regionalGridCounts.y);
    const float3 local = globePanelCoordinates(entry, region.panel);
    const float3 travel = globePanelCoordinates(ray, region.panel);
    const float2 increasing = step(local.xy * travel.z, travel.xy * local.z);
    const float2 boundary = clamp(floor(region.coordinates), 0.0, width - 1.0) + increasing;
    const float2 slope = tan((boundary / width - 0.5) * radians(90.0));
    const float2 sense = 2.0 * increasing - 1.0;
    const float2 closingSpeed = sense * (travel.xy - slope * travel.z);
    const float2 remaining = max(0.0, sense * (slope * local.z - local.xy));
    const float2 distance = float2(closingSpeed.x > 0.0 ? remaining.x / closingSpeed.x : 1.0e20,
                                   closingSpeed.y > 0.0 ? remaining.y / closingSpeed.y : 1.0e20);
    const float3 wall = distance.x < distance.y ? sense.x * float3(-1.0, 0.0, slope.x) :
                                                 sense.y * float3(0.0, -1.0, slope.y);
    nextWallNormal = globeWorldCoordinates(normalize(wall), region.panel);
    return min(distance.x, distance.y);
}

// Amanatides & Woo (1987), Fig. 1, interval order only (docs/credits.md).
// Angular cuts have no constant stride. Intersect each spherical cap over
// its own ray interval, including entry through the side of a taller column.
float intersectGlobeColumns(float3 closest, float3 ray, float halfPixelDistanceSquared,
                            out float distanceFromClosest, out float3 surfaceNormal, out GlobeRegion owner) {
    const float reference = uniforms.cameraPositionAndRadius.w;
    const float metersPerUnit = uniforms.regionalMapOptionsAndMetersPerOrbitalUnit.w;
    const float outer = reference + uniforms.mapCenterRadiansAndHeightBoundsMeters.w / metersPerUnit;
    const float impactSquared = dot(closest, closest);
    const float outerDiscriminant = outer * outer - impactSquared;
    const float halfChord = sqrt(max(0.0, outerDiscriminant));
    distanceFromClosest = -halfChord;
    surfaceNormal = float3(0.0);
    owner = {};
    if (outerDiscriminant <= -halfPixelDistanceSquared) return 0.0;

    float entryDistance = max(-halfChord, dot(uniforms.cameraPositionAndRadius.xyz - closest, ray));
    float3 wall = float3(0.0);
    // Each of six convex panels can cross at most two sets of width grid lines.
    const uint limit = 12u * uniforms.regionalGridCounts.y + 6u;
    for (uint visit = 0u; visit < limit; ++visit) {
        const float3 entry = closest + entryDistance * ray;
        const GlobeRegion region = locateThermalGlobeRegion(entry);
        const uint cell = globeColumnIndex(region);
        const float radius = reference + loadGlobeCellVisual(cell).w / metersPerUnit;
        const float discriminant = radius * radius - impactSquared;
        const float cap = sqrt(max(0.0, discriminant));
        if (discriminant > -halfPixelDistanceSquared && entryDistance <= cap) {
            const float distance = max(entryDistance, -cap);
            const float3 point = closest + distance * ray;
            const GlobeRegion candidate = locateThermalGlobeRegion(point);
            if (globeColumnIndex(candidate) == cell) {
                owner = candidate;
                distanceFromClosest = distance;
                surfaceNormal = visit > 0u && entryDistance > -cap ? wall : normalize(point);
                return smoothstep(-halfPixelDistanceSquared, halfPixelDistanceSquared, discriminant);
            }
        }
        // Move across a shared plane by a few binary32 roundoff units so both
        // panels agree on the new owner, without sampling at a fixed ray stride.
        entryDistance += globeColumnExit(entry, ray, region, wall) + 8.0 * 1.1920929e-7 * reference;
        if (entryDistance > halfChord) break;
    }
    return 0.0;
}
