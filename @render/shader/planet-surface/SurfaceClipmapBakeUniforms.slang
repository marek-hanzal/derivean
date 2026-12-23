#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"

// Matches SurfaceClipmapBakeUniforms in SurfaceClipmapBakeUniforms.hpp byte-for-byte (384 bytes).
struct SurfaceClipmapBakeUniforms {
    SurfaceClipmapUniforms surfaceClipmap;
    // x = ringOriginGridX, y = ringOriginGridY, z = ringIndex, w = anyRingHasOutgoingRadiance (0 or 1).
    int4 ringOriginAndIndex;
    // x = planetRadiusMeters, y = spacingMeters, z = ringBaseElevationMeters, w = inverseResolution.
    float4 planetAndSpacingMeters;
    // xyz = local Sun unit direction, w = effective solar irradiance scale (0.0 when daylight disabled).
    float4 localSunDirectionAndIrradiance;
    // xyz = local Moon unit direction, w = effective lunar irradiance scale (0.0 when daylight disabled).
    float4 localMoonDirectionAndIrradiance;
    // x = surfaceAtmosphericPressureScale (0 in vacuum), y = atmosphericScaleHeightMeters,
    // z = solarAngularRadiusRadians, w = lunarEclipseUmbraDepth in [0.0, 1.0].
    float4 atmosphericShellParameters;
    AtmosphericOpticalUniforms atmosphericOptics;
};

struct SurfaceClipmapBakeTexel {
    int ringIndex;
    int gridX;
    int gridY;
    uint2 texelCoordinates;
    float2 centerTextureCoordinates;
    float2 chartMeters;
    float planetRadiusMeters;
    float spacingMeters;
    float baseElevationMeters;
    float inverseResolution;
};

SurfaceClipmapBakeTexel resolveSurfaceClipmapBakeTexel(SurfaceClipmapBakeUniforms uniforms, uint2 threadCoordinates) {
    SurfaceClipmapBakeTexel texel;
    texel.ringIndex = uniforms.ringOriginAndIndex.z;
    texel.gridX = uniforms.ringOriginAndIndex.x + int(threadCoordinates.x);
    texel.gridY = uniforms.ringOriginAndIndex.y + int(threadCoordinates.y);
    texel.texelCoordinates = uint2(uint(texel.gridX) & 127u, uint(texel.gridY) & 127u);
    texel.planetRadiusMeters = uniforms.planetAndSpacingMeters.x;
    texel.spacingMeters = uniforms.planetAndSpacingMeters.y;
    texel.baseElevationMeters = uniforms.planetAndSpacingMeters.z;
    texel.inverseResolution = uniforms.planetAndSpacingMeters.w;
    texel.centerTextureCoordinates = (float2(texel.texelCoordinates) + 0.5) * texel.inverseResolution;
    texel.chartMeters = (float2(float(texel.gridX), float(texel.gridY)) + 0.5) * texel.spacingMeters;
    return texel;
}
