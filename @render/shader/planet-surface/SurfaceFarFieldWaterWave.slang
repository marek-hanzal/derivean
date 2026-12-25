// Shared Pass 1 & Pass 2 far-field clipmap upwind terrain wave sheltering helper.
// Pass 1 never receives per-vertex SWE localWaveExposure, so it sets alwaysEvaluateClipmapShelter = true to preserve
// coastal leeward bay sheltering even inside 0..128 m; Pass 2 evaluates clipmap sheltering strictly where
// farFieldWaveWeight > 1e-4 so the 0..98 m SWE core incurs zero extra march cost and blends seamlessly at 32 <-> 64 m.
// References: Booij, Ris & Holthuijsen (1999); Holthuijsen (2007 Ch. 7) (docs/credits.md).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "world/SurfaceWaterWaveDetail.slang"

float resolveClipmapShelteredWaterWaveExposure(
    PlanetSurfaceUniforms uniforms, float3 surfacePointChartMeters, float2 chartPositionMeters,
    float waterElevationMeters, float planetRadiusMeters, float baseLocalWaveExposure,
    out float2 dominantWindChartUnitOut, bool alwaysEvaluateClipmapShelter = false) {
    dominantWindChartUnitOut = resolveDominantWindChartUnit(
        uniforms.oceanWaveField, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz);
    const float clampedBaseExposure = saturate(baseLocalWaveExposure);
    if (clampedBaseExposure <= 1.0e-4 ||
        uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w <= 0.5) {
        return clampedBaseExposure;
    }
    const float farFieldWaveFactor = alwaysEvaluateClipmapShelter
        ? 1.0
        : evaluateOceanWaveFarFieldWeightFactor(
              uniforms.oceanWaveField, surfacePointChartMeters, planetRadiusMeters,
              uniforms.chartEastWorldAndReserved.xyz, uniforms.chartUpWorldAndReserved.xyz,
              uniforms.chartSouthWorldAndReserved.xyz);
    if (farFieldWaveFactor * clampedBaseExposure <= 1.0e-4) {
        return clampedBaseExposure;
    }
    const float significantWaveHeightMeters = uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y;
    const float clipmapShelterFactor = evaluateClipmapWaveShelterFactor(
        uniforms.surfaceClipmap, chartPositionMeters, waterElevationMeters, significantWaveHeightMeters,
        -dominantWindChartUnitOut);
    return clampedBaseExposure * lerp(1.0, clipmapShelterFactor, farFieldWaveFactor);
}

// Sunlight and moonlight entering a transparent water column pass through the flat water surface elevation in
// surfaceLightingClipmap rather than casting an opaque solid-rock horizon shadow onto the submerged Pass-1 seabed.
float resolveSurfaceShadowOriginElevationMeters(SurfaceClipmapUniforms clipmap, float2 chartPositionMeters,
    float surfaceElevationMeters, float waterWeight, float4 surfaceOpticalChannels, int baseClipmapRingIndex) {
    if (baseClipmapRingIndex >= 4 || waterWeight >= 0.05 || surfaceOpticalChannels.y <= 0.90 ||
        surfaceOpticalChannels.w >= 0.05) {
        return surfaceElevationMeters;
    }
    bool centerClipmapValid = false;
    float unusedSpacingMeters = 0.0;
    const float4 centerClipmapSample = sampleHeightAndEmissionClipmap(
        surfaceLightingClipmap, clipmap, chartPositionMeters, baseClipmapRingIndex, centerClipmapValid,
        unusedSpacingMeters);
    if (centerClipmapValid && centerClipmapSample.r > surfaceElevationMeters + 0.15) {
        return max(surfaceElevationMeters, centerClipmapSample.r);
    }
    return surfaceElevationMeters;
}

struct HorizonShadowStartParameters {
    float2 chartMeters;
    float elevationMeters;
    float minimumStartDistanceMeters;
};

// Offsets Ring 0 horizon shadow queries cleanly outside a 3D rock formation's own 4 m clipmap texel footprint so
// sunlit tower flanks never receive triangular self-shadow wedges while retaining shadows from taller neighbors.
HorizonShadowStartParameters resolveHorizonShadowStartParameters(
    bool isRockFormationSurface, float2 chartPositionMeters, float shadowOriginElevationMeters, float3 radialUp,
    float3 solidMacroNormal) {
    HorizonShadowStartParameters result;
    result.chartMeters = chartPositionMeters;
    result.elevationMeters = shadowOriginElevationMeters;
    result.minimumStartDistanceMeters = 0.0;
    if (isRockFormationSurface) {
        const float3 eastTangent = normalize(float3(1.0, 0.0, 0.0) - radialUp * radialUp.x);
        const float3 southTangent = normalize(cross(eastTangent, radialUp));
        const float2 horizontalNormal =
            float2(dot(solidMacroNormal, eastTangent), dot(solidMacroNormal, southTangent));
        result.chartMeters = chartPositionMeters + horizontalNormal * 3.0;
        result.elevationMeters = shadowOriginElevationMeters + 2.5;
        result.minimumStartDistanceMeters = 10.0;
    }
    return result;
}
