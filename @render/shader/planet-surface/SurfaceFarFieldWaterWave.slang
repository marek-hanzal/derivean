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
