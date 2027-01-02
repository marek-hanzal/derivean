// VolumeStack Pass 5 surficial mantle SDF evaluation: repose-bounded talus scree with basal contact skirts,
// root-bound soil cap with overhanging turf lip, glacial blue-ice & tensile crevasses, and wind-drifted snow.
#pragma once

#include "sparse-sdf/VolumeStackMantleModulators.slang"
#include "sparse-sdf/VolumeStackMantleOptics.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"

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
            const float talusBlend = smoothstep(0.02, 0.72, talusActivity) * smoothstep(0.05, 0.18, talusThickness);
            const float nonInflatingFloor = min(finalSdf, baseHeightfieldDistanceMeters);
            const float talusSdf = max(nonInflatingFloor, finalSdf - geometricDepositMeters);
            const float talusFilletRadius =
                computeBasalMantleContactFilletRadiusMeters(baseHeightfieldDistanceMeters, 0.24, 0.44) * talusBlend;
            const float merged =
                max(nonInflatingFloor, polynomialSmoothMin(finalSdf, talusSdf, max(talusFilletRadius, 1.0e-3)));
            const float opticalProximity =
                1.0 - smoothstep(0.0, 0.65, max(baseHeightfieldDistanceMeters - nominalDepositMeters, 0.0));
            const float exposedRockAboveTalus =
                saturate(fractureResult.exposedBlockRockMask) *
                (1.0 - smoothstep(0.0, 0.35, bedrockSignedDistanceMeters - talusSdf));
            talusWeight =
                saturate(talusActivity * opticalProximity * smoothstep(0.04, 0.25, nominalDepositMeters) *
                         (1.0 - 0.85 * exposedRockAboveTalus));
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
        const float lipExtension =
            min(maximumTurfLip, 0.22) * exp(-baseHeightfieldDistanceMeters * baseHeightfieldDistanceMeters * 0.90) *
            cutBankLipSlopeBand * bandACarvingEnvelope;
        const float soilSurfaceProximity = smoothstep(-4.5, -0.5, baseHeightfieldDistanceMeters);
        const float microReliefFlatnessGate = 1.0 - smoothstep(0.18, 0.42, slopeGradient);
        const float soilMicroUndulationMeters = clamp(
            slowModulators.soilMicroReliefValueAndGradient.x +
                dot(slowModulators.soilMicroReliefValueAndGradient.yzw, offsetFromCenterMeters),
            -0.11, 0.11);
        const float modulatedSoilCapMeters =
            max(soilCapThickness + soilMicroUndulationMeters * bareRockSuppression * microReliefFlatnessGate, 0.0);
        const float effectiveSoilMeters =
            (modulatedSoilCapMeters * gentleSlopeGate * bandACarvingEnvelope + lipExtension) * soilRetention *
            thermalSoilGate * (1.0 - fluidMask) * soilSurfaceProximity;
        if (effectiveSoilMeters > 1.0e-4) {
            const float nonInflatingFloor = min(finalSdf, baseHeightfieldDistanceMeters);
            const float soilSdf = max(nonInflatingFloor, finalSdf - effectiveSoilMeters);
            const float soilBasalFilletScale =
                computeBasalMantleContactFilletRadiusMeters(baseHeightfieldDistanceMeters, 2.0, 3.2);
            const float soilBlendRadius = min(0.38, effectiveSoilMeters * soilBasalFilletScale);
            finalSdf = max(nonInflatingFloor, polynomialSmoothMin(finalSdf, soilSdf, soilBlendRadius));
        }
        const float nominalSoilMeters =
            soilCapThickness * gentleSlopeGate * soilRetention * thermalSoilGate * (1.0 - fluidMask);
        const float soilPresenceSignal = max(nominalSoilMeters, lipExtension);
        if (soilPresenceSignal > 1.0e-4) {
            // Smooth gradual soil fade (0.02..0.22 m) + subtle organic edge warp prevents hard blocky turf cutoffs
            // where adjacent archetype recipes transition from bare bedrock to thin regolith cover.
            const float organicSoilPresence =
                max(soilPresenceSignal + slowModulators.mantleEdgeWarpSigned * 0.045, 0.0);
            const float soilFadeGate = smoothstep(0.02, 0.22, organicSoilPresence);
            const float organicSoilRetention =
                saturate(soilRetention + slowModulators.mantleEdgeWarpSigned * 0.14 *
                                             smoothstep(0.02, 0.18, soilRetention) *
                                             smoothstep(0.02, 0.18, 1.0 - soilRetention));
            soilWeight = saturate(organicSoilRetention * thermalSoilGate * (1.0 - fluidMask) *
                                  max(gentleSlopeGate, lipExtension * 4.0) * bareRockSuppression * soilFadeGate);
        }
    }

    // 3. Cryosphere compacted glacial blue-ice mantle + sharp 3D tensile crevasses.
    const float iceThickness = max(recipe.pass5Cryosphere.y, 0.0) * iceMask;
    if (iceThickness > 0.05 && temperatureKelvin < 276.0 && stackWeight > 1.0e-3) {
        const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, temperatureKelvin);
        const float iceSurfaceSdf = baseHeightfieldDistanceMeters;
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
            // True 1-Lipschitz Euclidean CSG trench subtraction preserves deep tensile crevasses with |grad| <= 1.35.
            const float crevasseHalfWidthMeters = crevasseAperture * 0.58 * patchMask;
            const float crevasseDepthMeters = min(crevasseAperture * 2.4, 2.2) * patchMask;
            const float wallSignedDistanceMeters = smoothDistanceToCleftMeters - crevasseHalfWidthMeters;
            const float floorSignedDistanceMeters = -(iceSurfaceSdf + crevasseDepthMeters);
            const float crevasseCavitySdf =
                polynomialSmoothMax(wallSignedDistanceMeters, floorSignedDistanceMeters, 0.24) +
                (1.0 - patchMask) * 0.85;
            sculptedIceSdf = polynomialSmoothMax(iceSurfaceSdf, -crevasseCavitySdf, 0.16);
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

    // 4. Wind-drifted leeward & ledge snow accumulation.
    const float snowThickness = min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35);
    const float snowColdGate = 1.0 - smoothstep(268.0, 276.0, temperatureKelvin);
    if (snowThickness > 0.02 && snowColdGate > 0.02) {
        const float snowSlopeRetention = 1.0 - smoothstep(0.65, 1.22, slopeGradient);
        const float driftNoise = slowModulators.snowDriftValueAndGradient.x +
                                 dot(slowModulators.snowDriftValueAndGradient.yzw, offsetFromCenterMeters);
        const float nominalSnowMeters = snowThickness * snowColdGate * snowSlopeRetention * driftNoise * (1.0 - fluidMask);
        const float geometricSnowMeters = nominalSnowMeters * bandACarvingEnvelope;
        if (geometricSnowMeters > 1.0e-4) {
            const float nonInflatingFloor = min(finalSdf, baseHeightfieldDistanceMeters);
            const float snowSdf = max(nonInflatingFloor, finalSdf - geometricSnowMeters * 0.45);
            const float snowBlendRadius = min(0.18, geometricSnowMeters * 2.0);
            finalSdf = max(nonInflatingFloor, polynomialSmoothMin(finalSdf, snowSdf, snowBlendRadius));
        }
        if (nominalSnowMeters > 1.0e-4) {
            snowWeight = saturate(snowColdGate * snowSlopeRetention * smoothstep(0.01, 0.25, nominalSnowMeters));
        }
    }

    result.signedDistanceMeters = finalSdf;
    if (evaluateOptics) {
        projectSurficialMantleOptics(chartPointMeters, columnContext, horizonSample, erosionResult, fractureResult,
                                     surfaceNormalChartUnit, continuousWaterFlagWeight, talusWeight, soilWeight,
                                     glacialIceWeight, snowWeight, result);
    }
    return result;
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
