#pragma once

#include "thermal-globe/ThermalGlobeUniforms.slang"

float3 directionFromThermalMapCoordinates(float2 latitudeLongitudeDegrees) {
    const float2 angle = radians(latitudeLongitudeDegrees);
    return float3(cos(angle.y) * cos(angle.x), sin(angle.y), -cos(angle.y) * sin(angle.x));
}

float3 sampleThermalGlobeRegion(float3 direction, ConstantBuffer<ThermalGlobeUniforms> uniforms) {
    int closestRegion = 0;
    float closestDot = -2.0;
    // The same nearest Voronoi center defines the CPU region at the landing point.
    for (int region = 0; region < postImpactPlanetRegionCount; ++region) {
        const float candidate = dot(direction, uniforms.regionalDirections[region].xyz);
        if (candidate > closestDot) {
            closestDot = candidate;
            closestRegion = region;
        }
    }
    return uniforms.regionalColors[closestRegion].xyz;
}
