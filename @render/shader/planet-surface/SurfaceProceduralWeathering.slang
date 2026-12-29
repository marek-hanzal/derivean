// Unified procedural surface weathering composition applied identically across Band A (VolumetricTerrain) and
// Band B (CdlodTerrain): curvature edge scour and crevice accumulation, vertical desert varnish / mineral runoff
// streaks, and Lekner & Dorf (1988) capillary wet contact darkening. Zero hardcoded material or biome branches.
// References: Lekner & Dorf (1988); Potter & Rossman (1977); Rusinkiewicz (2004); Jakob et al. (2014) (docs/credits.md).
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
    float3 viewDirectionUnit, float eyeDistanceMeters, float3 worldPositionDerivativeX, float3 worldPositionDerivativeY,
    float3 worldNormalDerivativeX, float3 worldNormalDerivativeY, float horizontalFootprintMeters,
    float verticalFootprintMeters, float4 weatheringAndHazeParameters
) {
    const float climaticMoisture = saturate(weatheringAndHazeParameters.x);
    const float climaticAridity = saturate(weatheringAndHazeParameters.y);
    const float nonMoltenMask = 1.0 - saturate(moltenPlateWeight);
    const float exposedRockMask = nonMoltenMask * (1.0 - saturate(snowIceCover));
    const float upwardCosine = saturate(dot(surfaceNormalUnit, radialUpUnit));

    float3 resolvedAlbedoRgb = baseAlbedoRgb;
    float resolvedRoughness = baseRoughness;
    float resolvedFilmWetness = baseEffectiveFilmWetness;
    float resolvedWetNormalFlattening = baseWetNormalFlattening;

    // 1. Curvature & cavity weathering + 2. Vertical weathering streaks gated on exposedRockMask > 1e-3 so
    // snowpack, glacial ice, and molten crust skip curvature and 3-octave 3D streak noise entirely.
    if (exposedRockMask > 1.0e-3) {
        const float scaledCurvature = evaluateScreenSpaceSurfaceCurvature(
            worldPositionDerivativeX, worldPositionDerivativeY, worldNormalDerivativeX, worldNormalDerivativeY,
            surfaceNormalUnit, viewDirectionUnit, eyeDistanceMeters);
        const float macroConvexity = smoothstep(0.06, 0.62, scaledCurvature);
        const float microConvexity =
            smoothstep(0.22, 0.72, combinedMicroHeight) * 0.32 +
            saturate(fractureProximity) * smoothstep(-0.05, 0.32, scaledCurvature) * 0.44;
        const float convexWearWeight =
            saturate(macroConvexity + microConvexity * (1.0 - 0.50 * macroConvexity)) * exposedRockMask;

        const float macroConcavity = smoothstep(0.06, 0.62, -scaledCurvature);
        const float occlusionConcavity =
            (1.0 - smoothstep(0.38, 0.88, combinedIndirectOcclusion)) * 0.62 +
            (1.0 - smoothstep(0.58, 0.92, cavityAmbientOcclusion)) * 0.38;
        const float concaveAccumulationWeight =
            saturate(max(macroConcavity, occlusionConcavity * 0.74) + 0.34 * macroConcavity * occlusionConcavity) *
            exposedRockMask;

        if (convexWearWeight > 1.0e-3) {
            const float albedoLuminance = dot(resolvedAlbedoRgb, float3(0.2126, 0.7152, 0.0722));
            const float3 desaturatedAlbedoRgb = lerp(resolvedAlbedoRgb, float3(albedoLuminance), 0.16 * convexWearWeight);
            resolvedAlbedoRgb = desaturatedAlbedoRgb * (1.0 + 0.14 * convexWearWeight);
            resolvedRoughness = lerp(resolvedRoughness, max(resolvedRoughness, 0.91), 0.45 * convexWearWeight);
        }
        if (concaveAccumulationWeight > 1.0e-3) {
            resolvedAlbedoRgb *= lerp(1.0, 0.72, concaveAccumulationWeight);
            const float dampCreviceRoughnessDrop = 0.08 * climaticMoisture * concaveAccumulationWeight;
            resolvedRoughness = max(resolvedRoughness - dampCreviceRoughnessDrop, 0.14);

            // Continuous moist-temperate moss/lichen/humus crevice tint driven strictly by moisture and temperature > 274 K.
            const float temperateTemperatureGate =
                smoothstep(274.0, 281.5, surfaceTemperatureKelvin) *
                (1.0 - smoothstep(308.0, 322.0, surfaceTemperatureKelvin));
            const float creviceShelterSlopeGate = smoothstep(0.18, 0.70, upwardCosine);
            const float creviceOrganicWeight =
                concaveAccumulationWeight * climaticMoisture * temperateTemperatureGate * creviceShelterSlopeGate;
            if (creviceOrganicWeight > 1.0e-3) {
                const float3 creviceHumusMossAlbedoRgb = float3(0.068, 0.098, 0.042);
                resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, creviceHumusMossAlbedoRgb, 0.34 * creviceOrganicWeight);
            }
        }

        // 2. Vertical weathering streaks (desert varnish / mineral runoff) on steep cliffs (> 45 deg, peak 75..90 deg).
        const float streakSurfaceMultiplier =
            exposedRockMask * (1.0 - 0.85 * organicVelvetFraction) * (0.45 + 0.55 * saturate(bedrockWeight));
        if (streakSurfaceMultiplier > 1.0e-3) {
            const float verticalStreakMask = evaluateVerticalMineralRunoffStreaks(
                materialCoordinatesMeters, stratigraphicHeightMeters, surfaceGrid, upwardCosine,
                horizontalFootprintMeters, verticalFootprintMeters);
            const float rockStreakExposure = verticalStreakMask * streakSurfaceMultiplier;
            if (rockStreakExposure > 1.0e-3) {
                const float varnishStrength = lerp(0.36, 0.56, climaticAridity);
                const float3 mineralVarnishTintRgb =
                    lerp(float3(0.036, 0.038, 0.035), float3(0.024, 0.019, 0.021), climaticAridity);
                resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, mineralVarnishTintRgb, rockStreakExposure * varnishStrength);
                const float varnishRoughnessDrop = lerp(0.09, 0.15, climaticAridity) * rockStreakExposure;
                resolvedRoughness = max(resolvedRoughness - varnishRoughnessDrop, 0.24);
            }
        }
    }

    // 3. Capillary wet contact band (~0.4..1.8 m above local liquid water) via Lekner & Dorf (1988) internal reflection.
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
            resolvedRoughness =
                min(resolvedRoughness, lerp(resolvedRoughness, capillaryTargetRoughness, capillaryBandWeight * nonOrganicWeight));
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
