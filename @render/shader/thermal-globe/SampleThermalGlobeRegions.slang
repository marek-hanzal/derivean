#pragma once

#include "thermal-globe/ThermalGlobeBuffers.slang"

float3 directionFromThermalMapCoordinates(float2 longitudeLatitudeDegrees) {
    const float2 angle = radians(longitudeLatitudeDegrees);
    if (abs(longitudeLatitudeDegrees.y) == 90.0) {
        return float3(0.0, sign(longitudeLatitudeDegrees.y), 0.0);
    }
    const float horizontal = cos(angle.y);
    return float3(abs(longitudeLatitudeDegrees.x) == 90.0 ? 0.0 : horizontal * cos(angle.x), sin(angle.y),
                  abs(longitudeLatitudeDegrees.x) == 180.0 ? 0.0 : -horizontal * sin(angle.x));
}

// Match world::locateSurfaceCell. Each pair of panels shares the first tangent.
// The second tangent and normal reverse together to keep the frame right handed.
float3 globePanelCoordinates(float3 value, uint panel) {
    const float3 cyclic = panel < 2u ? value.yzx : (panel < 4u ? value.zxy : value.xyz);
    return (panel & 1u) == 0u ? cyclic : float3(cyclic.x, -cyclic.yz);
}

struct GlobeRegion {
    uint panel;
    float2 coordinates;
};

GlobeRegion locateThermalGlobeRegion(float3 direction) {
    const float3 magnitude = abs(direction);
    const uint axis = magnitude.x >= max(magnitude.y, magnitude.z) ? 0u : (magnitude.y >= magnitude.z ? 1u : 2u);
    GlobeRegion region;
    region.panel = 2u * axis + (direction[axis] < 0.0 ? 1u : 0u);
    const float3 localDirection = globePanelCoordinates(direction, region.panel);
    const float2 angle = atan(localDirection.xy / localDirection.z);
    region.coordinates = (angle / radians(90.0) + 0.5) * float(uniforms.regionalGridCounts.y);
    return region;
}

uint globeColumnIndex(GlobeRegion region) {
    const uint panelWidth = uniforms.regionalGridCounts.y;
    const uint2 tile = uint2(clamp(floor(region.coordinates), 0.0, float(panelWidth - 1u)));
    return (region.panel * panelWidth + tile.y) * panelWidth + tile.x;
}

uint globeVisualIndex(GlobeRegion region) {
    // Radial layers share one CPU color across the grid, including when the mesh is visible.
    return uniforms.regionalGridCounts.z == 1u ? 0u : globeColumnIndex(region);
}
