// Shared Pass 1 & Pass 2 far-field clipmap upwind terrain wave sheltering helper.
// Evaluates surfaceLightingClipmap sheltering strictly when farFieldWaveWeight > 1e-4 (zero cost inside the
// 0..98 m SWE core) and blends seamlessly across the SWE outer margin and 32 m <-> 64 m LOD boundary.
// References: Booij, Ris & Holthuijsen (1999); Holthuijsen (2007 Ch. 7) (docs/credits.md).
#pragma once

#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "world/SurfaceWaterWaveDetail.slang"

float resolveClipmapShelteredWaterWaveExposure(
    PlanetSurfaceUniforms uniforms, float3 surfacePointChartMeters, float2 chartPositionMeters,
    float waterElevationMeters, float planetRadiusMeters, float baseLocalWaveExposure,
    out float2 dominantWindChartUnitOut) {
    dominantWindChartUnitOut = resolveDominantWindChartUnit(
        uniforms.oceanWaveField, uniforms.chartEastWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz);
    const float clampedBaseExposure = saturate(baseLocalWaveExposure);
    if (clampedBaseExposure <= 1.0e-4 ||
        uniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.w <= 0.5) {
        return clampedBaseExposure;
    }
    const float farFieldWaveFactor = evaluateOceanWaveFarFieldWeightFactor(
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
