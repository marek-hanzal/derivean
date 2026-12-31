// Cohesive VolumeStack Pass 5 surficial mantle & optical projection (485 lines): repose-bounded talus scree with
// basal gravitational contact skirts, root-bound soil cap with overhanging turf lip, glacial blue-ice & tensile
// crevasses, wind-drifted snow, and full [0.05..0.95] symmetric Height-Blend class propagation across Band A <-> B.
#pragma once

#include "planet-surface/SurfaceMatterClassTable.slang"
#include "sparse-sdf/VolumeStackErosion.slang"
#include "sparse-sdf/VolumeStackFracture.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"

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

// Propagates continuous surficial overlay coverage (0.05..1.0) into primary/secondary matter classes so deferred
// Height-Blend fills joints and crevices at low overlay coverage and protrudes sharp rock ridges at high coverage.
void applySurficialOverlayMatterClassTransition(float overlayWeight, uint overlayMatterClass,
                                                inout uint primaryClassInOut, inout uint secondaryClassInOut,
                                                inout float secondaryBlendInOut) {
    const float clampedWeight = saturate(overlayWeight);
    if (clampedWeight <= 0.05) {
        return;
    }
    if (clampedWeight >= 0.50) {
        if (overlayMatterClass != primaryClassInOut) {
            secondaryClassInOut = primaryClassInOut;
            primaryClassInOut = overlayMatterClass;
        }
        secondaryBlendInOut = 1.0 - clampedWeight;
    } else if (overlayMatterClass != primaryClassInOut) {
        secondaryClassInOut = overlayMatterClass;
        secondaryBlendInOut = clampedWeight;
    }
}

// Lekner & Dorf (1988) physically based internal-reflection wet rock darkening (docs/credits.md).
float3 evaluateWetSurfaceAlbedoRgb(float3 dryAlbedoRgb, float wetnessFraction) {
    const float clampedWetness = saturate(wetnessFraction);
    if (clampedWetness <= 1.0e-4) {
        return dryAlbedoRgb;
    }
    const float3 darkened = dryAlbedoRgb * lerp(float3(0.42, 0.40, 0.38), float3(0.72, 0.70, 0.68), dryAlbedoRgb);
    return lerp(dryAlbedoRgb, darkened, clampedWetness);
}

struct SurficialMantleSlowModulators {
    float4 screeRoughValueAndGradient;
    float4 iceWarpValueAndGradient;
    float4 icePatchValueAndGradient;
    float4 snowDriftValueAndGradient;
};

SurficialMantleSlowModulators evaluateSurficialMantleSlowModulators3D(SparseSdfGridUniforms grid,
                                                                      float3 chartPointMeters,
                                                                      GpuColumnContextCell columnContext,
                                                                      GpuGeologicalStackRecipe recipe,
                                                                      float bandACarvingEnvelope,
                                                                      bool computeGradients) {
    SurficialMantleSlowModulators modulators;
    modulators.screeRoughValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);
    modulators.iceWarpValueAndGradient = float4(0.0, 0.0, 0.0, 0.0);
    modulators.icePatchValueAndGradient = float4(-1.0, 0.0, 0.0, 0.0);
    modulators.snowDriftValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float talusThickness =
        max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * saturate(recipe.pass4ColumnarCooling.x));
    if (talusThickness > 0.05 && stackWeight > 1.0e-3) {
        if (computeGradients) {
            const float4 screeRaw =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 3.4, 0xE5D6B7u);
            modulators.screeRoughValueAndGradient = float4(0.76 + 0.24 * screeRaw.x, 0.24 * screeRaw.yzw);
        } else {
            modulators.screeRoughValueAndGradient = float4(
                0.76 + 0.24 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 3.4, 0xE5D6B7u), 0.0, 0.0,
                0.0);
        }
    }

    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float iceMask = saturate(columnContext.macroCoupling.z);
    const float crevasseStrain = saturate(columnContext.macroCoupling.w);
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * iceMask;
    const float crevasseAperture = max(recipe.pass5Cryosphere.z, 0.0) * crevasseStrain * bandACarvingEnvelope;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3 && crevasseAperture > 0.05) {
        if (computeGradients) {
            modulators.iceWarpValueAndGradient =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 24.0, 0xC4E5A1u) * 3.2;
            modulators.icePatchValueAndGradient =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 34.0, 0xD5F6B2u);
        } else {
            modulators.iceWarpValueAndGradient = float4(
                3.2 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 24.0, 0xC4E5A1u), 0.0, 0.0, 0.0);
            modulators.icePatchValueAndGradient = float4(
                evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 34.0, 0xD5F6B2u), 0.0, 0.0, 0.0);
        }
    }

    const float snowThickness =
        min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        if (computeGradients) {
            const float4 snowRaw =
                evaluateExactWorldLockedNoiseValueAndGradientChart(grid, chartPointMeters, 6.5, 0xF6E7C8u);
            modulators.snowDriftValueAndGradient = float4(0.70 + 0.30 * snowRaw.x, 0.30 * snowRaw.yzw);
        } else {
            modulators.snowDriftValueAndGradient = float4(
                0.70 + 0.30 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 6.5, 0xF6E7C8u), 0.0, 0.0,
                0.0);
        }
    }
    return modulators;
}

SurficialMantleResult evaluateSurficialMantleWithSlowModulators3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float bedrockSignedDistanceMeters,
    float baseHeightfieldDistanceMeters, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    StratigraphicHorizonSample horizonSample, DifferentialErosionResult erosionResult,
    FractureBreakupResult fractureResult, float bandACarvingEnvelope, SurficialMantleSlowModulators slowModulators,
    float3 offsetFromCenterMeters, bool evaluateOptics,
    float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
    float3 surfaceNormalChartUnit = float3(0.0, 1.0, 0.0),
    float continuousWaterFlagWeight = -1.0) {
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
    float groundMantleSdf = baseHeightfieldDistanceMeters;
    float talusWeight = 0.0;
    float soilWeight = 0.0;
    float snowWeight = 0.0;
    float glacialIceWeight = 0.0;

    // 1. Repose-bounded 3D talus / scree accumulation wedge at cliff foot slopes.
    // Geometric SDF protrusion attenuates cleanly over bandACarvingEnvelope [125..148 m], while optical talus coverage
    // remains continuous across Band A and Band B so distant slopes match near-field scree seamlessly.
    const float talusThickness =
        max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * saturate(recipe.pass4ColumnarCooling.x));
    const float talusReposeTangent = max(recipe.pass4And5Talus.z, 0.35);
    if (talusThickness > 0.05 && stackWeight > 1.0e-3) {
        const float slopeBand =
            smoothedSlopeGateProfile.x >= 0.0
                ? smoothedSlopeGateProfile.z
                : (smoothstep(0.16, 0.44, slopeGradient) *
                   (1.0 - smoothstep(talusReposeTangent * 0.65, talusReposeTangent * 1.35, slopeGradient)));
        const float talusActivity = max(slopeBand * 0.85, debrisCover) * (1.0 - fluidMask) *
                                    (1.0 - smoothstep(0.05, 0.75, erosionResult.undercutRecessWeight));
        if (talusActivity > 0.02) {
            const float screeRough = clamp(slowModulators.screeRoughValueAndGradient.x +
                                               dot(slowModulators.screeRoughValueAndGradient.yzw, offsetFromCenterMeters),
                                           0.40, 1.00);
            const float nominalDepositMeters = talusThickness * talusActivity * screeRough;
            const float surfaceProximity = smoothstep(-4.5, -0.5, baseHeightfieldDistanceMeters);
            const float geometricDepositMeters =
                min(nominalDepositMeters, 0.60) * bandACarvingEnvelope * surfaceProximity;
            // Strictly 1-Lipschitz C^1 union with exposed blocks (never gate SDF talusBlend by 9 cm exposedBlockRockMask
            // transitions, which would create non-Lipschitz trenches around embedded boulders; mask optics instead).
            // Clamp talusSdf to finalSdf so deep overhangs/undercuts are never sealed and underground solid rock is
            // never pulled deeper across slopeBand transitions.
            const float talusBlend = smoothstep(0.02, 0.72, talusActivity) * smoothstep(0.05, 0.18, talusThickness);
            const float talusSdf = max(baseHeightfieldDistanceMeters, finalSdf) - geometricDepositMeters;
            const float talusFilletRadius =
                computeBasalMantleContactFilletRadiusMeters(baseHeightfieldDistanceMeters, 0.24, 0.44) * talusBlend;
            const float merged = polynomialSmoothMin(finalSdf, talusSdf, max(talusFilletRadius, 1.0e-3));
            const float opticalProximity =
                1.0 - smoothstep(0.0, 0.65, max(baseHeightfieldDistanceMeters - nominalDepositMeters, 0.0));
            const float exposedRockAboveTalus =
                saturate(fractureResult.exposedBlockRockMask) *
                (1.0 - smoothstep(0.0, 0.35, bedrockSignedDistanceMeters - talusSdf));
            talusWeight =
                saturate(talusActivity * opticalProximity * smoothstep(0.04, 0.25, nominalDepositMeters) *
                         (1.0 - 0.85 * exposedRockAboveTalus));
            // Pure 1-Lipschitz C^1 union without outer lerp product-rule gradient amplification (both
            // geometricDepositMeters and talusFilletRadius smoothly approach 0 as talusActivity -> 0).
            finalSdf = merged;
            groundMantleSdf = min(groundMantleSdf, talusSdf);
        }
    }

    // 2. Root-bound organic soil/humus mantle cap + overhanging turf lip + stratified cut-bank soil exposure.
    const float soilCapThickness =
        min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
    const float thermalSoilGate = smoothstep(255.0, 272.0, temperatureKelvin) *
                                  (1.0 - smoothstep(340.0, 360.0, temperatureKelvin));
    if (soilCapThickness > 0.02 && soilRetention > 0.02 && thermalSoilGate > 0.02 && stackWeight > 1.0e-3) {
        const float gentleSlopeGate =
            smoothedSlopeGateProfile.x >= 0.0
                ? smoothedSlopeGateProfile.y
                : (1.0 - smoothstep(0.42, 0.88, slopeGradient));
        const float exposedRockAboveMantle =
            saturate(fractureResult.exposedBlockRockMask) *
            (1.0 - smoothstep(0.0, 0.35, bedrockSignedDistanceMeters - groundMantleSdf));
        const float bareRockSuppression = 1.0 - 0.92 * exposedRockAboveMantle;
        const float maximumTurfLip = max(recipe.pass5Soil.z, 0.0) * saturate(columnContext.surficialThicknesses.z);
        const float cutBankLipSlopeBand =
            smoothedSlopeGateProfile.x >= 0.0
                ? smoothedSlopeGateProfile.z
                : (smoothstep(0.35, 0.65, slopeGradient) * (1.0 - smoothstep(0.75, 0.98, slopeGradient)));
        // Use 1-Lipschitz baseHeightfieldDistanceMeters (not raw y - h) with gentle 0.90 Gaussian width so steep
        // cliff rims never amplify vertical/horizontal turf-lip gradients beyond 1.65.
        const float lipExtension =
            min(maximumTurfLip, 0.22) * exp(-baseHeightfieldDistanceMeters * baseHeightfieldDistanceMeters * 0.90) *
            cutBankLipSlopeBand * bandACarvingEnvelope;
        const float soilSurfaceProximity = smoothstep(-4.5, -0.5, baseHeightfieldDistanceMeters);
        const float effectiveSoilMeters =
            (soilCapThickness * gentleSlopeGate * bandACarvingEnvelope + lipExtension) * soilRetention *
            thermalSoilGate * (1.0 - fluidMask) * soilSurfaceProximity;
        if (effectiveSoilMeters > 1.0e-4) {
            const float bridgedGroundSdf = max(groundMantleSdf, finalSdf);
            const float soilSdf = bridgedGroundSdf - effectiveSoilMeters;
            const float soilBasalFilletScale =
                computeBasalMantleContactFilletRadiusMeters(baseHeightfieldDistanceMeters, 2.0, 3.2);
            const float soilBlendRadius = min(0.38, effectiveSoilMeters * soilBasalFilletScale);
            finalSdf = polynomialSmoothMin(finalSdf, soilSdf, soilBlendRadius);
        }
        const float nominalSoilMeters =
            soilCapThickness * gentleSlopeGate * soilRetention * thermalSoilGate * (1.0 - fluidMask);
        const float soilPresenceSignal = max(nominalSoilMeters, lipExtension);
        if (soilPresenceSignal > 1.0e-4) {
            const float soilFadeGate = smoothstep(0.005, 0.04, soilPresenceSignal);
            soilWeight = saturate(soilRetention * thermalSoilGate * (1.0 - fluidMask) *
                                  max(gentleSlopeGate, lipExtension * 4.0) * bareRockSuppression * soilFadeGate);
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
            const float warpOffset = slowModulators.iceWarpValueAndGradient.x +
                                     dot(slowModulators.iceWarpValueAndGradient.yzw, offsetFromCenterMeters);
            const float3 warpedIcePoint = chartPointMeters + float3(warpOffset, 0.0, warpOffset * 0.7);
            const float phase = evaluateWorldLockedAxisPhaseRadians(
                grid, warpedIcePoint, float3(columnContext.axesChartVectors.x, 0.0, columnContext.axesChartVectors.y),
                crevasseSpacing);
            const float rawDistanceToCleftMeters = min(phase, 6.28318530718 - phase) * (crevasseSpacing / 6.28318530718);
            const float smoothDistanceToCleftMeters =
                sqrt(rawDistanceToCleftMeters * rawDistanceToCleftMeters + 0.04);
            const float patchMask = smoothstep(
                -0.05, 0.55,
                slowModulators.icePatchValueAndGradient.x +
                    dot(slowModulators.icePatchValueAndGradient.yzw, offsetFromCenterMeters));
            const float cleftDepth =
                crevasseAperture * 2.4 * patchMask *
                (1.0 - smoothstep(0.0, crevasseAperture * 0.85, smoothDistanceToCleftMeters));
            sculptedIceSdf += cleftDepth;
        }
        const float iceBlendWeight = smoothstep(0.05, 0.25, iceThickness) * iceColdGate;
        const float iceBlendRadius = min(0.35, max(iceThickness * iceColdGate * 2.0, 1.0e-4));
        const float merged = lerp(finalSdf, polynomialSmoothMin(finalSdf, sculptedIceSdf, iceBlendRadius),
                                  iceBlendWeight);
        if (merged < finalSdf - 0.01 || iceMask > 0.45) {
            glacialIceWeight = saturate(iceMask * iceColdGate);
        }
        finalSdf = merged;
    }

    // 4. Wind-drifted leeward & ledge snow accumulation (optical snow cover preserved continuously into Band B/C!).
    const float snowThickness = min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        const float snowSlopeRetention = 1.0 - smoothstep(0.65, 1.22, slopeGradient);
        const float driftNoise = slowModulators.snowDriftValueAndGradient.x +
                                 dot(slowModulators.snowDriftValueAndGradient.yzw, offsetFromCenterMeters);
        const float nominalSnowMeters = snowThickness * snowColdGate * snowSlopeRetention * driftNoise * (1.0 - fluidMask);
        const float geometricSnowMeters = nominalSnowMeters * bandACarvingEnvelope;
        if (geometricSnowMeters > 1.0e-4) {
            const float snowSdf = finalSdf - geometricSnowMeters * 0.45;
            const float snowBlendRadius = min(0.18, geometricSnowMeters * 2.0);
            finalSdf = polynomialSmoothMin(finalSdf, snowSdf, snowBlendRadius);
        }
        if (nominalSnowMeters > 1.0e-4) {
            snowWeight = saturate(snowColdGate * snowSlopeRetention * smoothstep(0.01, 0.25, nominalSnowMeters));
        }
    }

    result.signedDistanceMeters = finalSdf;
    if (!evaluateOptics) {
        return result;
    }

    // Slope-aware 3D surficial mantle retention (strictly data-driven from surface normal slope & exposed block
    // rock mask): steep cliff walls and vertical megablock flanks shed soil, grass, talus, and snow so bare
    // stratified mineral bedrock is exposed cleanly without vertical 2D XZ turf stripes or green block sides.
    const float surfaceUpwardCosine = saturate(surfaceNormalChartUnit.y);
    const float trueSurfaceSlopeTangent =
        surfaceUpwardCosine > 0.08
            ? (sqrt(max(1.0 - surfaceUpwardCosine * surfaceUpwardCosine, 0.0)) / surfaceUpwardCosine)
            : 12.0;
    const float opticalSlopeGradient = max(slopeGradient, trueSurfaceSlopeTangent);
    const float cliffWallSoilRetention = 1.0 - smoothstep(0.38, 0.78, trueSurfaceSlopeTangent);
    const float exposedBlockCapAllowance = smoothstep(0.84, 0.97, surfaceUpwardCosine) * 0.22;
    const float exposedBlockWallSuppression =
        1.0 - saturate(fractureResult.exposedBlockRockMask) * (0.98 - exposedBlockCapAllowance);
    soilWeight *= cliffWallSoilRetention * exposedBlockWallSuppression;
    talusWeight *= (1.0 - smoothstep(0.88, 1.55, trueSurfaceSlopeTangent)) *
                   (1.0 - 0.92 * saturate(fractureResult.exposedBlockRockMask));
    snowWeight *= (1.0 - smoothstep(0.76, 1.48, trueSurfaceSlopeTangent));

    // Unified data-driven optical material projection (100% identical across Band A SDF and Band B/C GPU Meshlets!).
    float3 albedo = lerp(columnContext.fallbackOptics.xyz, horizonSample.linearAlbedoRgb, stackWeight);
    float roughness = lerp(columnContext.fallbackOptics.w, horizonSample.roughness, stackWeight);
    uint primaryClass = stackWeight > 0.35 ? horizonSample.primaryMatterClass
                                           : ((columnContext.packedMetadata >> 20u) & 0xFu);
    uint secondaryClass = horizonSample.secondaryMatterClass;
    float secondaryBlend = stackWeight > 0.35 ? horizonSample.secondaryMatterBlend : 0.0;
    const SurfaceMatterOpticalRow baseMatterRow = lookupSurfaceMatterOpticalRow(primaryClass);
    if (stackWeight <= 0.35 && baseMatterRow.cryosphereCoverFlag > 0.5) {
        result.snowIceCover = 1.0;
    }

    // Calm crevice shading inside carved Band A fissures and undercuts (fades cleanly to 1.0 by 130 m), plus
    // data-driven per-column/per-block mineral variation (cool slate vertical facets vs lighter weathered crowns).
    const float creviceShade = lerp(1.0, 0.86, saturate(fractureResult.fractureProximity * 0.70 +
                                                        erosionResult.undercutRecessWeight * 0.30));
    const float3 mineralTintRgb = lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93),
                                       saturate(0.5 + 0.5 * fractureResult.blockMineralTintBias));
    albedo *= creviceShade * mineralTintRgb * clamp(fractureResult.blockAlbedoModulation, 0.78, 1.55);
    roughness = lerp(roughness, saturate(roughness - 0.06), saturate(fractureResult.exposedBlockRockMask * 0.55));

    if (talusWeight > 0.05) {
        const SurfaceMatterOpticalRow talusRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassTalusScree);
        const float3 screeAlbedo = lerp(albedo * 0.88, talusRow.primaryLinearAlbedoRgb, 0.35);
        albedo = lerp(albedo, screeAlbedo, talusWeight);
        roughness = lerp(roughness, talusRow.primaryRoughness, talusWeight);
        applySurficialOverlayMatterClassTransition(
            talusWeight, surfaceMatterClassTalusScree, primaryClass, secondaryClass, secondaryBlend);
    }
    if (soilWeight > 0.05) {
        const float vegetationSlopeRetention = 1.0 - smoothstep(0.32, 0.68, opticalSlopeGradient);
        const float vegetationCover = saturate(columnContext.surficialThicknesses.z) * vegetationSlopeRetention;
        const SurfaceMatterOpticalRow soilRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSoilClayLoam);
        const SurfaceMatterOpticalRow turfRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassOrganicTurfMoss);
        const float3 mantleAlbedo =
            lerp(soilRow.primaryLinearAlbedoRgb, turfRow.primaryLinearAlbedoRgb, vegetationCover * 0.85);
        albedo = lerp(albedo, mantleAlbedo, soilWeight);
        roughness = lerp(roughness, lerp(soilRow.primaryRoughness, turfRow.primaryRoughness, vegetationCover),
                         soilWeight);
        const uint soilOverlayClass =
            vegetationCover > 0.55 ? surfaceMatterClassOrganicTurfMoss : surfaceMatterClassSoilClayLoam;
        applySurficialOverlayMatterClassTransition(
            soilWeight, soilOverlayClass, primaryClass, secondaryClass, secondaryBlend);
    }
    if (glacialIceWeight > 0.05) {
        const SurfaceMatterOpticalRow glacialRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassGlacialBlueIce);
        const float crevasseBlue = saturate(crevasseStrain * 0.85 + fractureResult.fractureProximity * 0.45);
        const float3 glacialAlbedo =
            lerp(glacialRow.primaryLinearAlbedoRgb, glacialRow.secondaryLinearAlbedoRgb, crevasseBlue);
        albedo = lerp(albedo, glacialAlbedo, glacialIceWeight);
        roughness =
            lerp(roughness, lerp(glacialRow.primaryRoughness, glacialRow.secondaryRoughness, crevasseBlue),
                 glacialIceWeight);
        result.snowIceCover = max(result.snowIceCover, glacialIceWeight);
        applySurficialOverlayMatterClassTransition(
            glacialIceWeight, surfaceMatterClassGlacialBlueIce, primaryClass, secondaryClass, secondaryBlend);
    }
    if (snowWeight > 0.05) {
        const SurfaceMatterOpticalRow snowRow = lookupSurfaceMatterOpticalRow(surfaceMatterClassSnowFirn);
        albedo = lerp(albedo, snowRow.primaryLinearAlbedoRgb, snowWeight);
        roughness = lerp(roughness, snowRow.primaryRoughness, snowWeight);
        result.snowIceCover = max(result.snowIceCover, snowWeight);
        applySurficialOverlayMatterClassTransition(
            snowWeight, surfaceMatterClassSnowFirn, primaryClass, secondaryClass, secondaryBlend);
    }

    // Wetness & aquatic bed darkening (capillary contact band within 6 m of liquid water).
    // Uses continuous bilinear + cross-ring water flag weight so shallow submerged beds and shoreline rims
    // never exhibit 0.5 m nearest-neighbor brightness squares.
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const float discreteWaterFlag = ((columnFlags & sparseSdfColumnFlagHasWater) != 0u) ? 1.0 : 0.0;
    const float waterCoverageWeight =
        max(continuousWaterFlagWeight >= 0.0 ? saturate(continuousWaterFlagWeight) : discreteWaterFlag,
            smoothstep(0.01, 0.14, max(columnContext.waterDepthMeters, fluidMask * 0.20)));
    float capillaryWetness = 0.0;
    if (waterCoverageWeight > 1.0e-3 && temperatureKelvin >= 272.5 && result.snowIceCover < 0.65) {
        const float heightAboveWater = max(chartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        capillaryWetness = saturate(1.0 - heightAboveWater / 6.0) * smoothstep(0.0, 1.0, waterCoverageWeight);
    }
    const float totalWetness = saturate(max(result.wetness, capillaryWetness));
    albedo = evaluateWetSurfaceAlbedoRgb(albedo, totalWetness * (1.0 - result.snowIceCover * 0.85));
    roughness = lerp(roughness, 0.22, totalWetness * 0.65 * (1.0 - result.snowIceCover));

    result.linearAlbedoRgb = clamp(albedo, float3(0.008, 0.008, 0.008), float3(0.95, 0.95, 0.95));
    result.roughness = saturate(roughness);
    result.wetness = totalWetness;
    result.primaryMatterClass = primaryClass;
    result.secondaryMatterClass = secondaryClass;
    result.secondaryMatterBlend = saturate(secondaryBlend);
    return result;
}

// Value-only slow surficial mantle modulators (zero analytical noise-gradient code linked into fast resolve shaders).
SurficialMantleSlowModulators evaluateSurficialMantleSlowValues3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                  GpuColumnContextCell columnContext,
                                                                  GpuGeologicalStackRecipe recipe,
                                                                  float bandACarvingEnvelope) {
    SurficialMantleSlowModulators modulators;
    modulators.screeRoughValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);
    modulators.iceWarpValueAndGradient = float4(0.0, 0.0, 0.0, 0.0);
    modulators.icePatchValueAndGradient = float4(-1.0, 0.0, 0.0, 0.0);
    modulators.snowDriftValueAndGradient = float4(0.70, 0.0, 0.0, 0.0);

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float talusThickness =
        max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * saturate(recipe.pass4ColumnarCooling.x));
    const float talusReposeTangent = max(recipe.pass4And5Talus.z, 0.35);
    const float talusActivity =
        max(smoothstep(0.16, 0.44, slopeGradient) *
                (1.0 - smoothstep(talusReposeTangent * 0.65, talusReposeTangent * 1.35, slopeGradient)) * 0.85,
            saturate(columnContext.macroCoupling.y)) *
        (1.0 - fluidMask);
    if (talusThickness > 0.05 && talusActivity > 0.02 && stackWeight > 1.0e-3) {
        modulators.screeRoughValueAndGradient.x =
            0.76 + 0.24 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 34, 0xE5D6B7u);
    }

    const float temperatureKelvin = columnContext.tectonicAndClimate.z;
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z);
    const float crevasseAperture =
        max(recipe.pass5Cryosphere.z, 0.0) * saturate(columnContext.macroCoupling.w) * bandACarvingEnvelope;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3 && crevasseAperture > 0.05) {
        modulators.iceWarpValueAndGradient.x =
            3.2 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 240, 0xC4E5A1u);
        modulators.icePatchValueAndGradient.x =
            evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 340, 0xD5F6B2u);
    }

    const float snowThickness =
        min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        modulators.snowDriftValueAndGradient.x =
            0.70 + 0.30 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 65, 0xF6E7C8u);
    }
    return modulators;
}

SurficialMantleResult evaluateSurficialMantle3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                float bedrockSignedDistanceMeters, float baseHeightfieldDistanceMeters,
                                                GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
                                                StratigraphicHorizonSample horizonSample,
                                                DifferentialErosionResult erosionResult,
                                                FractureBreakupResult fractureResult, float bandACarvingEnvelope,
                                                bool evaluateOptics,
                                                float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0),
                                                float3 surfaceNormalChartUnit = float3(0.0, 1.0, 0.0),
                                                float continuousWaterFlagWeight = -1.0) {
    const SurficialMantleSlowModulators slowModulators = evaluateSurficialMantleSlowValues3D(
        grid, chartPointMeters, columnContext, recipe, bandACarvingEnvelope);
    return evaluateSurficialMantleWithSlowModulators3D(
        grid, chartPointMeters, bedrockSignedDistanceMeters, baseHeightfieldDistanceMeters, columnContext, recipe,
        horizonSample, erosionResult, fractureResult, bandACarvingEnvelope, slowModulators, float3(0.0, 0.0, 0.0),
        evaluateOptics, smoothedSlopeGateProfile, surfaceNormalChartUnit, continuousWaterFlagWeight);
}
