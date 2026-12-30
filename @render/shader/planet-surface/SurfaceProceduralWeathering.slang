// Unified procedural surface weathering composition applied identically across Band A (SparseSdfTerrain) and
// Band B/C (GpuTerrainMeshlet): preserves physically based Lekner & Dorf (1988) capillary wet shoreline darkening
// while omitting curvature/AO double-dipping and artificial black varnish ink filaments (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceWeatheringFields.slang"

struct SurfaceProceduralWeatheringResult {
    float3 albedoRgb;
    float roughness;
    float effectiveFilmWetness;
    float wetNormalFlattening;
};

SurfaceProceduralWeatheringResult applyProceduralSurfaceWeathering(
    float3 baseAlbedoRgb, float baseRoughness, float baseEffectiveFilmWetness, float baseWetNormalFlattening,
    float existingWetness, float waterContactProximity, float fractureProximity, float combinedMicroHeight,
    float cavityAmbientOcclusion, float combinedIndirectOcclusion, float organicVelvetFraction, float bedrockWeight,
    float snowIceCover, float moltenPlateWeight, float surfaceTemperatureKelvin, float3 materialCoordinatesMeters,
    float stratigraphicHeightMeters, uint4 surfaceGrid, float3 surfaceNormalUnit, float3 radialUpUnit,
    float analyticalScaledCurvature, float horizontalFootprintMeters, float verticalFootprintMeters,
    float4 weatheringAndHazeParameters
) {
    const float nonMoltenMask = 1.0 - saturate(moltenPlateWeight);
    const float exposedRockMask = nonMoltenMask * (1.0 - saturate(snowIceCover));
    const float upwardCosine = saturate(dot(surfaceNormalUnit, radialUpUnit));

    float3 resolvedAlbedoRgb = baseAlbedoRgb;
    float resolvedRoughness = baseRoughness;
    float resolvedFilmWetness = baseEffectiveFilmWetness;
    float resolvedWetNormalFlattening = baseWetNormalFlattening;

    // Physically based capillary wet contact band (~0.4..1.8 m above local liquid water) via Lekner & Dorf (1988).
    const float clampedProximity = saturate(waterContactProximity);
    if (clampedProximity > 0.02 && surfaceTemperatureKelvin >= 272.5 && exposedRockMask > 1.0e-3) {
        const float heightAboveWaterMeters = (1.0 - clampedProximity) * 6.0;
        const float capillaryRiseMeters = lerp(1.24, 1.85, upwardCosine) + combinedMicroHeight * 0.26;
        const float capillaryBandWeight =
            (1.0 - smoothstep(0.18, max(capillaryRiseMeters, 0.48), heightAboveWaterMeters)) *
            smoothstep(0.02, 0.10, clampedProximity) * exposedRockMask;
        if (capillaryBandWeight > 1.0e-3) {
            // Exact Lekner & Dorf (1988) Eqs. 2-4 (n = 1.333, R_l = 0.02037, p = 0.471): rich saturated wet darkening.
            const float3 leknerDorfWetAlbedoRgb =
                (resolvedAlbedoRgb * (0.97963 * 0.529)) /
                max(float3(1.0, 1.0, 1.0) - 0.471 * resolvedAlbedoRgb, float3(0.25, 0.25, 0.25));
            const float additionalDarkeningWeight =
                saturate(capillaryBandWeight - existingWetness * 0.55) * (1.0 - 0.30 * organicVelvetFraction);
            resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, leknerDorfWetAlbedoRgb, additionalDarkeningWeight);

            const float nonOrganicWeight = 1.0 - 0.85 * organicVelvetFraction;
            const float capillaryTargetRoughness = lerp(0.21, 0.12, smoothstep(0.32, 0.94, capillaryBandWeight));
            resolvedRoughness = min(
                resolvedRoughness, lerp(resolvedRoughness, capillaryTargetRoughness, capillaryBandWeight * nonOrganicWeight));
            resolvedFilmWetness = max(resolvedFilmWetness, capillaryBandWeight * 0.96 * nonOrganicWeight);
            resolvedWetNormalFlattening = min(resolvedWetNormalFlattening, 1.0 - 0.52 * capillaryBandWeight);
        }
    }

    SurfaceProceduralWeatheringResult result;
    result.albedoRgb = clamp(resolvedAlbedoRgb, float3(0.0015), float3(0.98));
    result.roughness = clamp(resolvedRoughness, 0.10, 0.97);
    result.effectiveFilmWetness = saturate(resolvedFilmWetness);
    result.wetNormalFlattening = clamp(resolvedWetNormalFlattening, 0.25, 1.0);
    return result;
}
