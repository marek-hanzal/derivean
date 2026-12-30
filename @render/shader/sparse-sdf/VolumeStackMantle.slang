// Cohesive VolumeStack Pass 5 surficial mantle & optical projection (254 lines): repose-bounded talus scree,
// root-bound soil cap with overhanging turf lip, glacial blue-ice & tensile crevasses, wind-drifted snow, and
// data-driven physical optical projection (Lekner & Dorf 1988 wet darkening; Kokaly et al. 2017 albedos).
#pragma once

#include "sparse-sdf/VolumeStackErosion.slang"
#include "sparse-sdf/VolumeStackFracture.slang"

struct SurficialMantleResult {
    float signedDistanceMeters;
    float3 linearAlbedoRgb;
    float roughness;
    float wetness;
    float snowIceCover;
    uint primaryMatterClass;
    uint secondaryMatterClass;
    float secondaryMatterBlend;
};

// Lekner & Dorf (1988) physically based internal-reflection wet rock darkening (docs/credits.md).
float3 evaluateWetSurfaceAlbedoRgb(float3 dryAlbedoRgb, float wetnessFraction) {
    const float clampedWetness = saturate(wetnessFraction);
    if (clampedWetness <= 1.0e-4) {
        return dryAlbedoRgb;
    }
    const float3 darkened = dryAlbedoRgb * lerp(float3(0.42, 0.40, 0.38), float3(0.72, 0.70, 0.68), dryAlbedoRgb);
    return lerp(dryAlbedoRgb, darkened, clampedWetness);
}

SurficialMantleResult evaluateSurficialMantle3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                float bedrockSignedDistanceMeters, float baseHeightfieldDistanceMeters,
                                                GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                                StratigraphicHorizonSample horizonSample,
                                                DifferentialErosionResult erosionResult,
                                                FractureBreakupResult fractureResult, float bandACarvingEnvelope,
                                                bool evaluateOptics) {
    SurficialMantleResult result;
    result.signedDistanceMeters = bedrockSignedDistanceMeters;
    result.linearAlbedoRgb = horizonSample.linearAlbedoRgb;
    result.roughness = horizonSample.roughness;
    result.wetness = saturate(max(columnContext.surficialThicknesses.w, columnContext.fluidWetness));
    result.snowIceCover = 0.0;
    result.primaryMatterClass = horizonSample.primaryMatterClass;
    result.secondaryMatterClass = horizonSample.secondaryMatterClass;
    result.secondaryMatterBlend = horizonSample.secondaryMatterBlend;

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float debrisCover = saturate(columnContext.macroCoupling.y);
    const float iceMask = saturate(columnContext.macroCoupling.z);
    const float crevasseStrain = saturate(columnContext.macroCoupling.w);
    const float soilRetention = saturate(columnContext.gatesAndExposure.x);

    float finalSdf = bedrockSignedDistanceMeters;
    float talusWeight = 0.0;
    float soilWeight = 0.0;
    float snowWeight = 0.0;
    float glacialIceWeight = 0.0;

    // 1. Repose-bounded 3D talus / scree accumulation wedge at cliff foot slopes.
    const float talusThickness = max(recipe.pass4And5Talus.w, 0.0);
    const float talusReposeTangent = max(recipe.pass4And5Talus.z, 0.35);
    if (talusThickness > 0.05 && stackWeight > 1.0e-3) {
        const float slopeBand = smoothstep(0.18, 0.45, slopeGradient) *
                                (1.0 - smoothstep(talusReposeTangent * 0.90, talusReposeTangent * 1.45, slopeGradient));
        const float talusActivity = max(slopeBand * 0.85, debrisCover) * (1.0 - fluidMask);
        if (talusActivity > 0.02) {
            const float screeRough =
                0.70 + 0.30 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 2.6, 0xE5D6B7u);
            const float depositMeters = talusThickness * talusActivity * screeRough * bandACarvingEnvelope;
            const float talusSdf = baseHeightfieldDistanceMeters - depositMeters;
            const float merged = polynomialSmoothMin(finalSdf, talusSdf, 0.55);
            if (merged < finalSdf - 0.01) {
                talusWeight = saturate(talusActivity * (1.0 - smoothstep(0.0, 0.45, talusSdf - merged)));
            }
            finalSdf = merged;
        }
    }

    // 2. Root-bound organic soil/humus mantle cap + overhanging turf lip + stratified cut-bank soil exposure.
    const float soilCapThickness =
        min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
    const float thermalSoilGate = smoothstep(255.0, 272.0, temperatureKelvin) * (1.0 - smoothstep(340.0, 360.0, temperatureKelvin));
    if (soilCapThickness > 0.02 && soilRetention > 0.02 && thermalSoilGate > 0.02 && stackWeight > 1.0e-3) {
        const float gentleSlopeGate = 1.0 - smoothstep(0.42, 0.95, slopeGradient);
        const float maximumTurfLip = max(recipe.pass5Soil.z, 0.0) * saturate(columnContext.surficialThicknesses.z);
        const float heightOffset = chartPointMeters.y - columnContext.elevationAndWater.x;
        const float lipExtension = maximumTurfLip * exp(-heightOffset * heightOffset * 6.0) *
                                   smoothstep(0.35, 0.85, slopeGradient) * bandACarvingEnvelope;
        const float effectiveSoilMeters =
            (soilCapThickness * gentleSlopeGate + lipExtension) * soilRetention * thermalSoilGate * (1.0 - fluidMask);
        if (effectiveSoilMeters > 0.01) {
            const float soilSdf = baseHeightfieldDistanceMeters - effectiveSoilMeters;
            const float merged = polynomialSmoothMin(finalSdf, soilSdf, 0.24);
            if (merged < finalSdf - 0.005 || gentleSlopeGate > 0.5) {
                soilWeight = saturate(soilRetention * thermalSoilGate * max(gentleSlopeGate, lipExtension * 4.0));
            }
            finalSdf = merged;
        }
    }

    // 3. Cryosphere compacted glacial blue-ice mantle + sharp 3D tensile crevasses.
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * iceMask;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3) {
        const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, temperatureKelvin);
        const float iceSurfaceSdf = baseHeightfieldDistanceMeters - iceThickness * iceColdGate * bandACarvingEnvelope;
        float sculptedIceSdf = iceSurfaceSdf;
        const float crevasseAperture = max(recipe.pass5Cryosphere.z, 0.0) * crevasseStrain * bandACarvingEnvelope;
        if (crevasseAperture > 0.05) {
            const float crevasseSpacing = 9.5;
            const float warpOffset =
                3.2 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 24.0, 0xC4E5A1u);
            const float3 warpedIcePoint = chartPointMeters + float3(warpOffset, 0.0, warpOffset * 0.7);
            const float phase = evaluateWorldLockedAxisPhaseRadians(
                grid, warpedIcePoint, float3(columnContext.axesChartVectors.x, 0.0, columnContext.axesChartVectors.y),
                crevasseSpacing);
            const float rawDistanceToCleftMeters = min(phase, 6.28318530718 - phase) * (crevasseSpacing / 6.28318530718);
            const float smoothDistanceToCleftMeters =
                sqrt(rawDistanceToCleftMeters * rawDistanceToCleftMeters + 0.04);
            const float patchMask =
                smoothstep(-0.05, 0.55, evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 34.0, 0xD5F6B2u));
            const float cleftDepth =
                crevasseAperture * 2.4 * patchMask *
                (1.0 - smoothstep(0.0, crevasseAperture * 0.85, smoothDistanceToCleftMeters));
            sculptedIceSdf += cleftDepth;
        }
        const float merged = polynomialSmoothMin(finalSdf, sculptedIceSdf, 0.35);
        if (merged < finalSdf - 0.01 || iceMask > 0.45) {
            glacialIceWeight = saturate(iceMask * iceColdGate);
        }
        finalSdf = merged;
    }

    // 4. Wind-drifted leeward & ledge snow accumulation.
    const float snowThickness = min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        const float snowSlopeRetention = 1.0 - smoothstep(0.65, 1.22, slopeGradient);
        const float driftNoise =
            0.70 + 0.30 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 6.5, 0xF6E7C8u);
        const float effectiveSnowMeters =
            snowThickness * snowColdGate * snowSlopeRetention * driftNoise * (1.0 - fluidMask) * bandACarvingEnvelope;
        if (effectiveSnowMeters > 0.01) {
            const float snowSdf = finalSdf - effectiveSnowMeters * 0.45;
            finalSdf = polynomialSmoothMin(finalSdf, snowSdf, 0.18);
            snowWeight = saturate(snowColdGate * snowSlopeRetention * smoothstep(0.02, 0.25, effectiveSnowMeters));
        }
    }

    result.signedDistanceMeters = finalSdf;
    if (!evaluateOptics) {
        return result;
    }

    // Data-driven optical material projection (evaluated once per ray hit!).
    float3 albedo = lerp(columnContext.fallbackOptics.xyz, horizonSample.linearAlbedoRgb, stackWeight);
    float roughness = lerp(columnContext.fallbackOptics.w, horizonSample.roughness, stackWeight);
    uint primaryClass = stackWeight > 0.35 ? horizonSample.primaryMatterClass
                                           : ((columnContext.packedMetadata >> 20u) & 0xFu);
    uint secondaryClass = horizonSample.secondaryMatterClass;
    float secondaryBlend = horizonSample.secondaryMatterBlend;

    // Fissure and undercut overhang ambient darkening.
    const float creviceShade = lerp(1.0, 0.56, saturate(fractureResult.fractureProximity * 0.80 +
                                                        erosionResult.undercutRecessWeight * 0.35));
    albedo *= creviceShade;

    if (talusWeight > 0.05) {
        const float3 screeAlbedo = lerp(albedo * 0.88, float3(0.24, 0.22, 0.20), 0.35);
        albedo = lerp(albedo, screeAlbedo, talusWeight);
        roughness = lerp(roughness, 0.88, talusWeight);
        if (talusWeight > 0.50) {
            secondaryClass = primaryClass;
            primaryClass = 6u; // surfaceMatterClassTalusScree
            secondaryBlend = 1.0 - talusWeight;
        }
    }
    if (soilWeight > 0.05) {
        const float vegetationCover = saturate(columnContext.surficialThicknesses.z);
        const float3 soilAlbedo = float3(0.095, 0.074, 0.052);
        const float3 mossTurfAlbedo = float3(0.068, 0.128, 0.044);
        const float3 mantleAlbedo = lerp(soilAlbedo, mossTurfAlbedo, vegetationCover * 0.85);
        albedo = lerp(albedo, mantleAlbedo, soilWeight);
        roughness = lerp(roughness, lerp(0.89, 0.92, vegetationCover), soilWeight);
        if (soilWeight > 0.45) {
            secondaryClass = primaryClass;
            primaryClass = vegetationCover > 0.38 ? 9u : 7u; // OrganicTurfMoss / SoilClayLoam
            secondaryBlend = 1.0 - soilWeight;
        }
    }
    if (glacialIceWeight > 0.05) {
        const float crevasseBlue = saturate(crevasseStrain * 0.85 + fractureResult.fractureProximity * 0.45);
        const float3 glacialAlbedo = lerp(float3(0.62, 0.74, 0.84), float3(0.26, 0.52, 0.70), crevasseBlue);
        albedo = lerp(albedo, glacialAlbedo, glacialIceWeight);
        roughness = lerp(roughness, lerp(0.42, 0.26, crevasseBlue), glacialIceWeight);
        result.snowIceCover = max(result.snowIceCover, glacialIceWeight);
        if (glacialIceWeight > 0.45) {
            secondaryClass = primaryClass;
            primaryClass = 11u; // GlacialBlueIce
            secondaryBlend = 1.0 - glacialIceWeight;
        }
    }
    if (snowWeight > 0.05) {
        albedo = lerp(albedo, float3(0.82, 0.85, 0.90), snowWeight);
        roughness = lerp(roughness, 0.52, snowWeight);
        result.snowIceCover = max(result.snowIceCover, snowWeight);
        if (snowWeight > 0.45) {
            secondaryClass = primaryClass;
            primaryClass = 10u; // SnowFirn
            secondaryBlend = 1.0 - snowWeight;
        }
    }

    // Wetness & aquatic bed darkening (capillary contact band within 6 m of liquid water).
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    float capillaryWetness = 0.0;
    if ((columnFlags & sparseSdfColumnFlagHasWater) != 0u && temperatureKelvin >= 272.5 && result.snowIceCover < 0.65) {
        const float heightAboveWater = max(chartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        capillaryWetness = saturate(1.0 - heightAboveWater / 6.0);
    }
    const float totalWetness = saturate(max(result.wetness, capillaryWetness));
    albedo = evaluateWetSurfaceAlbedoRgb(albedo, totalWetness * (1.0 - result.snowIceCover * 0.85));
    roughness = lerp(roughness, 0.22, totalWetness * 0.65 * (1.0 - result.snowIceCover));

    // Smoothly blend Band A VolumeStack surface optics AND matter classes into Band B macro fallbackOptics across
    // the outer 99..137 m transition band so the 135 m Band A <-> Band B seam is visually seamless!
    const float observerDistanceMeters = length(chartPointMeters - grid.observerChartAndElapsedSeconds.xyz);
    const float bandACutoutMeters = max(grid.chartUpWorldAndBandACutout.w, 60.0);
    const float bandAOpticsWeight =
        1.0 - smoothstep(max(bandACutoutMeters - 36.0, 32.0), bandACutoutMeters + 2.0, observerDistanceMeters);
    const uint fallbackMatterClass = (columnContext.packedMetadata >> 20u) & 0xFu;
    albedo = lerp(columnContext.fallbackOptics.xyz, albedo, bandAOpticsWeight);
    roughness = lerp(columnContext.fallbackOptics.w, roughness, bandAOpticsWeight);
    if (bandAOpticsWeight < 0.999) {
        if (bandAOpticsWeight < 0.5) {
            secondaryClass = primaryClass;
            primaryClass = fallbackMatterClass;
            secondaryBlend = bandAOpticsWeight;
        } else {
            secondaryClass = fallbackMatterClass;
            secondaryBlend = 1.0 - bandAOpticsWeight;
        }
    }

    result.linearAlbedoRgb = clamp(albedo, float3(0.008), float3(0.95));
    result.roughness = saturate(roughness);
    result.wetness = totalWetness;
    result.primaryMatterClass = primaryClass;
    result.secondaryMatterClass = secondaryClass;
    result.secondaryMatterBlend = saturate(secondaryBlend);
    return result;
}
